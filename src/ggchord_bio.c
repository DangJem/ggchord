#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <float.h>

/* =========================================================================
 * 1. High-Speed 4-Bitmask IUPAC Multi-Motif DNA Scanner
 *    (find_restriction_sites & find_common_features DNA)
 * ========================================================================= */

static inline uint8_t iupac_mask(unsigned char c) {
  switch (c) {
    case 'A': case 'a': return 1;
    case 'C': case 'c': return 2;
    case 'G': case 'g': return 4;
    case 'T': case 't': case 'U': case 'u': return 8;
    case 'R': case 'r': return 1 | 4;
    case 'Y': case 'y': return 2 | 8;
    case 'S': case 's': return 2 | 4;
    case 'W': case 'w': return 1 | 8;
    case 'K': case 'k': return 4 | 8;
    case 'M': case 'm': return 1 | 2;
    case 'B': case 'b': return 2 | 4 | 8;
    case 'D': case 'd': return 1 | 4 | 8;
    case 'H': case 'h': return 1 | 2 | 8;
    case 'V': case 'v': return 1 | 2 | 4;
    case 'N': case 'n': return 15;
    default: return 0;
  }
}

static inline int base_to_2bit(uint8_t mask) {
  switch (mask) {
    case 1: return 0;
    case 2: return 1;
    case 4: return 2;
    case 8: return 3;
    default: return -1;
  }
}

#define HIT_CHUNK_CAP 4096

typedef struct HitChunk {
  int motif_id[HIT_CHUNK_CAP];
  int start_pos[HIT_CHUNK_CAP];
  int len;
  struct HitChunk *next;
} HitChunk;

typedef struct {
  HitChunk *head;
  HitChunk *tail;
  R_xlen_t total;
} HitBuf;

static inline void hitbuf_init(HitBuf *hb) {
  hb->head = NULL;
  hb->tail = NULL;
  hb->total = 0;
}

static inline void hitbuf_push(HitBuf *hb, int mid, int pos) {
  if (!hb->tail || hb->tail->len == HIT_CHUNK_CAP) {
    HitChunk *ch = (HitChunk *)R_alloc(1, sizeof(HitChunk));
    ch->len = 0;
    ch->next = NULL;
    if (hb->tail) hb->tail->next = ch;
    else hb->head = ch;
    hb->tail = ch;
  }
  int k = hb->tail->len++;
  hb->tail->motif_id[k] = mid;
  hb->tail->start_pos[k] = pos;
  hb->total++;
}

/*
 * Scans `s_search` (uppercase/mixed DNA string of length L_search) against
 * a character vector `s_motifs` of length M, emitting all hits with 1-based
 * start <= max_start (for circular wrap handling) and start + motif_len - 1 <= L_search.
 * Exact IUPAC semantics: matches where (seq_mask & motif_mask) != 0 AND seq_mask != 0
 * (note: R regex [ACGT] matches only A,C,G,T — so seq base must be an exact ACGT base
 *  satisfying (seq_mask & motif_mask) == seq_mask!).
 */
SEXP c_iupac_scan_all(SEXP s_search, SEXP s_motifs, SEXP s_max_start) {
  if (!isString(s_search) || LENGTH(s_search) < 1 || STRING_ELT(s_search, 0) == NA_STRING ||
      !isString(s_motifs)) {
    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, allocVector(INTSXP, 0));
    SET_VECTOR_ELT(out, 1, allocVector(INTSXP, 0));
    UNPROTECT(1);
    return out;
  }
  const char *seq_str = CHAR(STRING_ELT(s_search, 0));
  size_t L_sz = strlen(seq_str);
  if (L_sz > (size_t)INT_MAX) Rf_error("c_iupac_scan_all(): sequence exceeds INT_MAX length");
  int L = (int)L_sz;
  int max_start = asInteger(s_max_start);
  if (max_start == NA_INTEGER || max_start > L) max_start = L;
  int M = LENGTH(s_motifs);

  if (L <= 0 || M <= 0 || max_start <= 0) {
    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, allocVector(INTSXP, 0));
    SET_VECTOR_ELT(out, 1, allocVector(INTSXP, 0));
    UNPROTECT(1);
    return out;
  }

  /* Encode search sequence into 4-bit exact ACGT masks (0 for non-ACGT) */
  uint8_t *seq = (uint8_t *)R_alloc((size_t)L, sizeof(uint8_t));
  int8_t *seq2 = (int8_t *)R_alloc((size_t)L, sizeof(int8_t));
  for (int i = 0; i < L; i++) {
    uint8_t mk = iupac_mask((unsigned char)seq_str[i]);
    int b2 = base_to_2bit(mk);
    seq[i] = (b2 >= 0) ? mk : 0;
    seq2[i] = (int8_t)b2;
  }

  /* Build 4-mer direct index (256 buckets) over sequence positions 0 .. L-4 */
  int *head4 = (int *)R_alloc(256, sizeof(int));
  for (int b = 0; b < 256; b++) head4[b] = -1;
  int n4 = L >= 4 ? (L - 3) : 0;
  int *next4 = (int *)R_alloc((size_t)(n4 > 0 ? n4 : 1), sizeof(int));
  for (int i = n4 - 1; i >= 0; i--) {
    int b0 = seq2[i], b1 = seq2[i + 1], b2 = seq2[i + 2], b3 = seq2[i + 3];
    if ((b0 | b1 | b2 | b3) >= 0) {
      int code = (b0 << 6) | (b1 << 4) | (b2 << 2) | b3;
      next4[i] = head4[code];
      head4[code] = i;
    } else {
      next4[i] = -1;
    }
  }

  /* Also build 2-mer direct index (16 buckets) for short/highly-ambiguous motifs with 2-3bp exact run */
  int *head2 = (int *)R_alloc(16, sizeof(int));
  for (int b = 0; b < 16; b++) head2[b] = -1;
  int n2 = L >= 2 ? (L - 1) : 0;
  int *next2 = (int *)R_alloc((size_t)(n2 > 0 ? n2 : 1), sizeof(int));
  for (int i = n2 - 1; i >= 0; i--) {
    int b0 = seq2[i], b1 = seq2[i + 1];
    if ((b0 | b1) >= 0) {
      int code = (b0 << 2) | b1;
      next2[i] = head2[code];
      head2[code] = i;
    } else {
      next2[i] = -1;
    }
  }

  HitBuf hb;
  hitbuf_init(&hb);
  uint8_t *pat = NULL;
  int pat_cap = 0;

  for (int mi = 0; mi < M; mi++) {
    if ((mi & 255) == 0) R_CheckUserInterrupt();
    SEXP m_elt = STRING_ELT(s_motifs, mi);
    if (m_elt == NA_STRING) continue;
    const char *ms = CHAR(m_elt);
    size_t mlen_sz = strlen(ms);
    if (mlen_sz == 0 || mlen_sz > (size_t)L) continue;
    int mlen = (int)mlen_sz;
    int lim = L - mlen + 1;
    if (lim > max_start) lim = max_start;
    if (lim <= 0) continue;

    if (mlen > pat_cap) {
      pat_cap = mlen + 64;
      pat = (uint8_t *)R_alloc((size_t)pat_cap, sizeof(uint8_t));
    }

    /* Find longest contiguous exact ACGT run in motif for seed indexing */
    int best_run_pos = -1, best_run_len = 0;
    int cur_pos = -1, cur_len = 0;
    for (int k = 0; k < mlen; k++) {
      uint8_t mk = iupac_mask((unsigned char)ms[k]);
      pat[k] = mk;
      if (base_to_2bit(mk) >= 0) {
        if (cur_len == 0) cur_pos = k;
        cur_len++;
        if (cur_len > best_run_len) {
          best_run_len = cur_len;
          best_run_pos = cur_pos;
        }
      } else {
        cur_len = 0;
      }
    }

    if (best_run_len >= 4) {
      int off = best_run_pos;
      int code = (base_to_2bit(pat[off]) << 6) | (base_to_2bit(pat[off + 1]) << 4) |
                 (base_to_2bit(pat[off + 2]) << 2) | base_to_2bit(pat[off + 3]);
      for (int p = head4[code]; p >= 0; p = next4[p]) {
        int s = p - off;
        if (s < 0 || s >= lim) continue;
        int ok = 1;
        for (int k = 0; k < mlen; k++) {
          uint8_t sb = seq[s + k];
          if ((sb & pat[k]) == 0) { ok = 0; break; }
        }
        if (ok) hitbuf_push(&hb, mi + 1, s + 1);
      }
    } else if (best_run_len >= 2) {
      int off = best_run_pos;
      int code = (base_to_2bit(pat[off]) << 2) | base_to_2bit(pat[off + 1]);
      for (int p = head2[code]; p >= 0; p = next2[p]) {
        int s = p - off;
        if (s < 0 || s >= lim) continue;
        int ok = 1;
        for (int k = 0; k < mlen; k++) {
          uint8_t sb = seq[s + k];
          if ((sb & pat[k]) == 0) { ok = 0; break; }
        }
        if (ok) hitbuf_push(&hb, mi + 1, s + 1);
      }
    } else {
      for (int s = 0; s < lim; s++) {
        int ok = 1;
        for (int k = 0; k < mlen; k++) {
          uint8_t sb = seq[s + k];
          if ((sb & pat[k]) == 0) { ok = 0; break; }
        }
        if (ok) hitbuf_push(&hb, mi + 1, s + 1);
      }
    }
  }

  SEXP s_mid = PROTECT(allocVector(INTSXP, hb.total));
  SEXP s_pos = PROTECT(allocVector(INTSXP, hb.total));
  if (hb.total > 0) {
    int *d_mid = INTEGER(s_mid);
    int *d_pos = INTEGER(s_pos);
    R_xlen_t off = 0;
    for (HitChunk *ch = hb.head; ch != NULL; ch = ch->next) {
      memcpy(d_mid + off, ch->motif_id, (size_t)ch->len * sizeof(int));
      memcpy(d_pos + off, ch->start_pos, (size_t)ch->len * sizeof(int));
      off += ch->len;
    }
  }
  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, s_mid);
  SET_VECTOR_ELT(out, 1, s_pos);

  UNPROTECT(3);
  return out;
}

/* =========================================================================
 * 2. Safe O(nr)-Memory Semi-Global Levenshtein DP
 *    Replaces utils::adist(reference, target, partial = TRUE, counts = TRUE)
 *    which crashes with TRE regcomp OOM on 10kb+ sequences.
 *    Returns integer vector of length 6: c(distance, ins, del, sub, first, last)
 *    with 1-based inclusive target offsets [first, last].
 *    The endpoint variant also retains these six values for each target end.
 * ========================================================================= */

typedef struct {
  int cost;
  int ins;
  int del;
  int sub;
  int start; /* 0-based target start index */
} DpCell;

static void c_semi_global_adist_compute(const char *ref, const char *tar,
    int nr, int nt, int *out, int *ends) {
  DpCell *prev = (DpCell *)R_alloc((size_t)(nr + 1), sizeof(DpCell));
  DpCell *curr = (DpCell *)R_alloc((size_t)(nr + 1), sizeof(DpCell));

  /* Initialize column j = 0: transforming ref[0..i-1] to empty string requires i deletions */
  for (int i = 0; i <= nr; i++) {
    prev[i].cost = i;
    prev[i].ins = 0;
    prev[i].del = i;
    prev[i].sub = 0;
    prev[i].start = 0;
  }

  DpCell best = prev[nr];
  int best_end = 0; /* 1-based inclusive end in target (0 means empty) */

  for (int j = 1; j <= nt; j++) {
    if ((j & 255) == 0) R_CheckUserInterrupt();
    char tj = tar[j - 1];
    /* Free leading target skip: alignment can start at target position j (0-based) */
    curr[0].cost = 0;
    curr[0].ins = 0;
    curr[0].del = 0;
    curr[0].sub = 0;
    curr[0].start = j;

    for (int i = 1; i <= nr; i++) {
      int is_sub = (ref[i - 1] != tj) ? 1 : 0;
      /* 1. Diagonal: match or substitution */
      int c_diag = prev[i - 1].cost + is_sub;
      /* 2. Left (from prev[i]): insertion in target (extra char tj) */
      int c_ins = prev[i].cost + 1;
      /* 3. Up (from curr[i-1]): deletion from reference (skip ref[i-1]) */
      int c_del = curr[i - 1].cost + 1;

      if (c_diag <= c_ins && c_diag <= c_del) {
        curr[i].cost = c_diag;
        curr[i].ins = prev[i - 1].ins;
        curr[i].del = prev[i - 1].del;
        curr[i].sub = prev[i - 1].sub + is_sub;
        curr[i].start = prev[i - 1].start;
      } else if (c_ins <= c_del) {
        curr[i].cost = c_ins;
        curr[i].ins = prev[i].ins + 1;
        curr[i].del = prev[i].del;
        curr[i].sub = prev[i].sub;
        curr[i].start = prev[i].start;
      } else {
        curr[i].cost = c_del;
        curr[i].ins = curr[i - 1].ins;
        curr[i].del = curr[i - 1].del + 1;
        curr[i].sub = curr[i - 1].sub;
        curr[i].start = curr[i - 1].start;
      }
    }

    if (ends) {
      R_xlen_t row = j - 1;
      ends[row] = curr[nr].cost;
      ends[row + (R_xlen_t)nt] = curr[nr].ins;
      ends[row + (R_xlen_t)nt * 2] = curr[nr].del;
      ends[row + (R_xlen_t)nt * 3] = curr[nr].sub;
      ends[row + (R_xlen_t)nt * 4] = curr[nr].start + 1;
      ends[row + (R_xlen_t)nt * 5] = j;
    }

    int cand_indel = curr[nr].ins + curr[nr].del;
    int best_indel = best.ins + best.del;
    int cand_span = j - curr[nr].start;
    int best_span = best_end - best.start;
    if (curr[nr].cost < best.cost ||
        (curr[nr].cost == best.cost &&
         (cand_indel < best_indel || (cand_indel == best_indel && cand_span > best_span)))) {
      best = curr[nr];
      best_end = j;
    }

    DpCell *tmp = prev; prev = curr; curr = tmp;
  }

  out[0] = best.cost;
  out[1] = best.ins;
  out[2] = best.del;
  out[3] = best.sub;
  out[4] = best.start + 1; /* 1-based inclusive first */
  out[5] = best_end;       /* 1-based inclusive last */
}

static SEXP c_semi_global_adist_impl(SEXP s_ref, SEXP s_tar, int collect_ends) {
  SEXP ans = PROTECT(allocVector(INTSXP, 6));
  int *out = INTEGER(ans);
  if (!isString(s_ref) || LENGTH(s_ref) < 1 || STRING_ELT(s_ref, 0) == NA_STRING ||
      !isString(s_tar) || LENGTH(s_tar) < 1 || STRING_ELT(s_tar, 0) == NA_STRING) {
    for (int k = 0; k < 6; k++) out[k] = NA_INTEGER;
    if (collect_ends) {
      SEXP result = PROTECT(allocVector(VECSXP, 2));
      SEXP endpoints = PROTECT(allocMatrix(INTSXP, 0, 6));
      SET_VECTOR_ELT(result, 0, ans);
      SET_VECTOR_ELT(result, 1, endpoints);
      UNPROTECT(3);
      return result;
    }
    UNPROTECT(1);
    return ans;
  }
  const char *ref = CHAR(STRING_ELT(s_ref, 0));
  const char *tar = CHAR(STRING_ELT(s_tar, 0));
  size_t nr_sz = strlen(ref);
  size_t nt_sz = strlen(tar);
  if (nr_sz > (size_t)(INT_MAX - 1) || nt_sz > (size_t)(INT_MAX - 1)) {
    Rf_error("c_semi_global_adist(): input exceeds INT_MAX length");
  }
  int nr = (int)nr_sz;
  int nt = (int)nt_sz;

  if (!collect_ends) {
    if (nr == 0 || nt == 0) {
      out[0] = nr; out[1] = 0; out[2] = nr; out[3] = 0; out[4] = 1; out[5] = 0;
      UNPROTECT(1);
      return ans;
    }
    c_semi_global_adist_compute(ref, tar, nr, nt, out, NULL);
    UNPROTECT(1);
    return ans;
  }

  SEXP endpoints = PROTECT(allocMatrix(INTSXP, nt, 6));
  c_semi_global_adist_compute(ref, tar, nr, nt, out, INTEGER(endpoints));
  SEXP result = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(result, 0, ans);
  SET_VECTOR_ELT(result, 1, endpoints);
  UNPROTECT(3);
  return result;
}

SEXP c_semi_global_adist(SEXP s_ref, SEXP s_tar) {
  return c_semi_global_adist_impl(s_ref, s_tar, 0);
}

/* Keep the best minimum-edit path at each target end for disjoint-copy recovery. */
SEXP c_semi_global_adist_ends(SEXP s_ref, SEXP s_tar) {
  return c_semi_global_adist_impl(s_ref, s_tar, 1);
}

/* =========================================================================
 * 3. Fast 2D Link Deduplication Kernel (exact / coordinates / overlap)
 * ========================================================================= */

static inline double c_interval_recip_ov(double a1, double a2, double b1, double b2,
    double width) {
  if (!R_FINITE(a1) || !R_FINITE(a2) || !R_FINITE(b1) || !R_FINITE(b2)) return 0.0;
  double lo1 = a1 < a2 ? a1 : a2, hi1 = a1 > a2 ? a1 : a2;
  double lo2 = b1 < b2 ? b1 : b2, hi2 = b1 > b2 ? b1 : b2;
  double lo = fmax(lo1, lo2), hi = fmin(hi1, hi2);
  if (hi < lo) return 0.0;
  double ov = hi - lo + width;
  double denom = fmax(hi1 - lo1 + width, hi2 - lo2 + width);
  /* Coincident zero-width point intervals describe the same position. */
  return denom == 0.0 ? 1.0 : ov / denom;
}

typedef struct {
  double start;
  int rank;
} LinkStart;

static int c_link_start_order(const void *pa, const void *pb) {
  const LinkStart *a = (const LinkStart *)pa;
  const LinkStart *b = (const LinkStart *)pb;
  if (a->start < b->start) return -1;
  if (a->start > b->start) return 1;
  return (a->rank > b->rank) - (a->rank < b->rank);
}

static int c_link_start_bound(const LinkStart *index, int n, double value, int inclusive) {
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (index[mid].start < value || (inclusive && index[mid].start == value)) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/* For positive reciprocal overlap, a matching interval cannot start farther
 * away than its maximum admissible length. Pad the bounds for roundoff. */
static void c_link_start_range(const LinkStart *index, int n, double lo, double hi,
    double ratio, double width, int *first, int *last) {
  double lower = lo - (hi - lo + width) / ratio;
  double upper = hi + width;
  double margin = 8.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(lower), fmax(fabs(upper), fabs(lo))));
  lower = R_FINITE(lower) ? lower - margin : R_NegInf;
  upper = R_FINITE(upper) ? upper + margin : R_PosInf;
  *first = c_link_start_bound(index, n, lower, 0);
  *last = c_link_start_bound(index, n, upper, 1);
}

SEXP c_dedup_links_group(SEXP s_qs, SEXP s_qe, SEXP s_ss, SEXP s_se,
                         SEXP s_dir, SEXP s_ord, SEXP s_by,
                         SEXP s_tol, SEXP s_min_ov, SEXP s_q_width, SEXP s_s_width) {
  if (TYPEOF(s_qs) != REALSXP || TYPEOF(s_qe) != REALSXP ||
      TYPEOF(s_ss) != REALSXP || TYPEOF(s_se) != REALSXP ||
      TYPEOF(s_dir) != INTSXP || TYPEOF(s_ord) != INTSXP)
    Rf_error("c_dedup_links_group(): invalid coordinate or index type");
  int m = LENGTH(s_ord);
  int n_total = LENGTH(s_qs);
  if (LENGTH(s_qe) != n_total || LENGTH(s_ss) != n_total ||
      LENGTH(s_se) != n_total || LENGTH(s_dir) != n_total)
    Rf_error("c_dedup_links_group(): mismatched coordinate lengths");
  const double *qs = REAL(s_qs), *qe = REAL(s_qe);
  const double *ss = REAL(s_ss), *se = REAL(s_se);
  const int *dir = INTEGER(s_dir);
  const int *ord = INTEGER(s_ord);
  int by = asInteger(s_by); /* 1=exact, 2=coordinates, 3=overlap */
  double tol = asReal(s_tol);
  double min_ov = asReal(s_min_ov);
  double q_width = asReal(s_q_width), s_width = asReal(s_s_width);
  if ((q_width != 0.0 && q_width != 1.0) ||
      (s_width != 0.0 && s_width != 1.0))
    Rf_error("c_dedup_links_group(): invalid domain width");

  SEXP s_keep = PROTECT(allocVector(LGLSXP, m));
  SEXP s_rep = PROTECT(allocVector(INTSXP, m));
  int *keep = LOGICAL(s_keep);
  int *rep = INTEGER(s_rep);

  int *kept_idx = (int *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(int));
  double *k_qlo = (double *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(double));
  double *k_qhi = (double *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(double));
  double *k_slo = (double *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(double));
  double *k_shi = (double *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(double));
  int *k_dir = (int *)R_alloc((size_t)(m > 0 ? m : 1), sizeof(int));
  int n_kept = 0;

  LinkStart *qindex = NULL, *sindex = NULL;
  for (int i = 0; i < m; i++) {
    if ((i & 511) == 0) R_CheckUserInterrupt();
    if (ord[i] < 1 || ord[i] > n_total) Rf_error("c_dedup_links_group(): index out of bounds");
    int cur = ord[i] - 1;

    /* Dense groups often have only a few survivors and are cheaper to
     * scan. Build the spatial indices only when the survivor pool grows. */
    if (by == 3 && min_ov > 0.0 && !qindex && n_kept >= 128) {
      qindex = (LinkStart *)R_alloc((size_t)m, sizeof(LinkStart));
      sindex = (LinkStart *)R_alloc((size_t)m, sizeof(LinkStart));
      for (int j = 0; j < m; j++) {
        if (ord[j] < 1 || ord[j] > n_total) Rf_error("c_dedup_links_group(): index out of bounds");
        int at = ord[j] - 1;
        qindex[j].start = R_FINITE(qs[at]) && R_FINITE(qe[at]) ? fmin(qs[at], qe[at]) : R_PosInf;
        sindex[j].start = R_FINITE(ss[at]) && R_FINITE(se[at]) ? fmin(ss[at], se[at]) : R_PosInf;
        qindex[j].rank = sindex[j].rank = j;
      }
      qsort(qindex, (size_t)m, sizeof(LinkStart), c_link_start_order);
      qsort(sindex, (size_t)m, sizeof(LinkStart), c_link_start_order);
    }
    double a1 = qs[cur], a2 = qe[cur], b1 = ss[cur], b2 = se[cur];
    double qlo = a1 < a2 ? a1 : a2, qhi = a1 > a2 ? a1 : a2;
    double slo = b1 < b2 ? b1 : b2, shi = b1 > b2 ? b1 : b2;
    int cd = dir[cur];
    int dup_of = NA_INTEGER;

    const LinkStart *search = NULL;
    int first = 0, last = 0;
    if (qindex && R_FINITE(qlo) && R_FINITE(qhi) && R_FINITE(slo) && R_FINITE(shi)) {
      int qfirst, qlast, sfirst, slast;
      c_link_start_range(qindex, m, qlo, qhi, min_ov, q_width, &qfirst, &qlast);
      c_link_start_range(sindex, m, slo, shi, min_ov, s_width, &sfirst, &slast);
      if (qlast - qfirst <= slast - sfirst) {
        search = qindex; first = qfirst; last = qlast;
      } else {
        search = sindex; first = sfirst; last = slast;
      }
    }

    if (search && last - first < n_kept) {
      /* The axis order is spatial, but the representative is always the
       * earliest surviving rank. Do not let a closer late hit replace it. */
      int best = i;
      for (int k = first; k < last; k++) {
        int rank = search[k].rank;
        if (rank >= best || !keep[rank]) continue;
        int prev = ord[rank] - 1;
        if (cd == NA_INTEGER || dir[prev] == NA_INTEGER || dir[prev] != cd) continue;
        if (c_interval_recip_ov(qs[prev], qe[prev], a1, a2, q_width) >= min_ov &&
            c_interval_recip_ov(ss[prev], se[prev], b1, b2, s_width) >= min_ov) {
          best = rank;
          dup_of = prev + 1;
        }
      }
    } else for (int j = 0; j < n_kept; j++) {
      if (cd == NA_INTEGER || k_dir[j] == NA_INTEGER || k_dir[j] != cd) continue;
      if (by == 3) {
        if (!R_FINITE(qlo) || !R_FINITE(qhi) || !R_FINITE(slo) || !R_FINITE(shi)) continue;
        if (!R_FINITE(k_qlo[j]) || !R_FINITE(k_qhi[j]) || !R_FINITE(k_slo[j]) || !R_FINITE(k_shi[j])) continue;
        if (min_ov > 0.0 &&
            (qhi < k_qlo[j] || qlo > k_qhi[j] || shi < k_slo[j] || slo > k_shi[j])) continue;
        int prev = kept_idx[j];
        double qr = c_interval_recip_ov(qs[prev], qe[prev], a1, a2, q_width);
        if (qr < min_ov) continue;
        double sr = c_interval_recip_ov(ss[prev], se[prev], b1, b2, s_width);
        if (sr >= min_ov) { dup_of = prev + 1; break; }
      } else if (by == 2) {
        int prev = kept_idx[j];
        if (fabs(qs[prev] - a1) <= tol && fabs(qe[prev] - a2) <= tol &&
            fabs(ss[prev] - b1) <= tol && fabs(se[prev] - b2) <= tol) {
          dup_of = prev + 1; break;
        }
      } else {
        int prev = kept_idx[j];
        if (qs[prev] == a1 && qe[prev] == a2 && ss[prev] == b1 && se[prev] == b2) {
          dup_of = prev + 1; break;
        }
      }
    }

    if (dup_of == NA_INTEGER) {
      keep[i] = 1;
      rep[i] = NA_INTEGER;
      kept_idx[n_kept] = cur;
      k_qlo[n_kept] = qlo; k_qhi[n_kept] = qhi;
      k_slo[n_kept] = slo; k_shi[n_kept] = shi;
      k_dir[n_kept] = cd;
      n_kept++;
    } else {
      keep[i] = 0;
      rep[i] = dup_of;
    }
  }

  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, s_keep);
  SET_VECTOR_ELT(out, 1, s_rep);
  UNPROTECT(3);
  return out;
}

/* =========================================================================
 * 4. Fast Protein Approximate Ungapped Scan & Gapped Seed-Window Voting
 * ========================================================================= */

SEXP c_protein_ungapped_hits(SEXP s_ref, SEXP s_target, SEXP s_min_id, SEXP s_min_cov) {
  SEXP cs_ref = STRING_ELT(s_ref, 0);
  SEXP cs_tar = STRING_ELT(s_target, 0);
  if (cs_ref == NA_STRING || cs_tar == NA_STRING) {
    SEXP empty = PROTECT(allocVector(VECSXP, 5));
    for (int k = 0; k < 5; k++) SET_VECTOR_ELT(empty, k, allocVector(REALSXP, 0));
    UNPROTECT(1);
    return empty;
  }
  const char *ref = CHAR(cs_ref);
  const char *tar = CHAR(cs_tar);
  int nr = (int)strlen(ref);
  int nt = (int)strlen(tar);
  double min_id = asReal(s_min_id);
  double min_cov = asReal(s_min_cov);

  int cap = 16, nh = 0;
  const void *vmax = vmaxget();
  int *h_start = (int *)R_alloc((size_t)cap, sizeof(int));
  double *h_id = (double *)R_alloc((size_t)cap, sizeof(double));
  double *h_cov = (double *)R_alloc((size_t)cap, sizeof(double));
  int *h_len = (int *)R_alloc((size_t)cap, sizeof(int));
  int *h_rlo = (int *)R_alloc((size_t)cap, sizeof(int));

  /* offset matches R's 1-based starts in (2 - nr) .. nt, shifted by -1 for 0-based C */
  for (int off = 1 - nr; off < nt; off++) {
    if (off % 4096 == 0) R_CheckUserInterrupt();
    int rlo = off < 0 ? -off : 0;
    int rhi = nr < (nt - off) ? nr : (nt - off);
    int ov = rhi - rlo;
    if (ov <= 0) continue;
    double cov = (double)ov / (double)nr;
    if (cov < min_cov) continue;
    int max_mm = (int)floor((1.0 - min_id) * (double)ov + 1e-12);
    int mm = 0;
    const char *rp = ref + rlo;
    const char *tp = tar + (off + rlo);
    for (int k = 0; k < ov; k++) {
      if (rp[k] != tp[k]) {
        if (++mm > max_mm) break;
      }
    }
    if (mm <= max_mm) {
      double id = (double)(ov - mm) / (double)ov;
      if (id >= min_id) {
        if (nh >= cap) {
          int ncap = cap * 2;
          int *ns = (int *)R_alloc((size_t)ncap, sizeof(int));
          double *nid = (double *)R_alloc((size_t)ncap, sizeof(double));
          double *ncv = (double *)R_alloc((size_t)ncap, sizeof(double));
          int *nl = (int *)R_alloc((size_t)ncap, sizeof(int));
          int *nrlo = (int *)R_alloc((size_t)ncap, sizeof(int));
          memcpy(ns, h_start, (size_t)nh * sizeof(int));
          memcpy(nid, h_id, (size_t)nh * sizeof(double));
          memcpy(ncv, h_cov, (size_t)nh * sizeof(double));
          memcpy(nl, h_len, (size_t)nh * sizeof(int));
          memcpy(nrlo, h_rlo, (size_t)nh * sizeof(int));
          h_start = ns; h_id = nid; h_cov = ncv; h_len = nl; h_rlo = nrlo;
          cap = ncap;
        }
        h_start[nh] = off + rlo + 1;
        h_id[nh] = id;
        h_cov[nh] = cov;
        h_len[nh] = ov;
        h_rlo[nh] = rlo + 1;
        nh++;
      }
    }
  }

  SEXP ans = PROTECT(allocVector(VECSXP, 5));
  SEXP s_st = PROTECT(allocVector(INTSXP, nh));
  SEXP s_id = PROTECT(allocVector(REALSXP, nh));
  SEXP s_cv = PROTECT(allocVector(REALSXP, nh));
  SEXP s_ln = PROTECT(allocVector(INTSXP, nh));
  SEXP s_rl = PROTECT(allocVector(INTSXP, nh));
  for (int i = 0; i < nh; i++) {
    INTEGER(s_st)[i] = h_start[i];
    REAL(s_id)[i] = h_id[i];
    REAL(s_cv)[i] = h_cov[i];
    INTEGER(s_ln)[i] = h_len[i];
    INTEGER(s_rl)[i] = h_rlo[i];
  }
  SET_VECTOR_ELT(ans, 0, s_st);
  SET_VECTOR_ELT(ans, 1, s_id);
  SET_VECTOR_ELT(ans, 2, s_cv);
  SET_VECTOR_ELT(ans, 3, s_ln);
  SET_VECTOR_ELT(ans, 4, s_rl);
  vmaxset(vmax);
  UNPROTECT(6);
  return ans;
}

typedef struct {
  int pos;
  int delta;
} SeedEvt;

static int c_cmp_seed_evt(const void *pa, const void *pb) {
  const SeedEvt *a = (const SeedEvt *)pa;
  const SeedEvt *b = (const SeedEvt *)pb;
  if (a->pos < b->pos) return -1;
  if (a->pos > b->pos) return 1;
  return 0;
}

SEXP c_protein_gapped_windows(SEXP s_ref, SEXP s_target, SEXP s_edits) {
  SEXP cs_ref = STRING_ELT(s_ref, 0);
  SEXP cs_tar = STRING_ELT(s_target, 0);
  int edits = asInteger(s_edits);
  if (cs_ref == NA_STRING || cs_tar == NA_STRING || edits < 0) {
    return allocMatrix(INTSXP, 0, 2);
  }
  const char *ref = CHAR(cs_ref);
  const char *tar = CHAR(cs_tar);
  int nr = (int)strlen(ref);
  int nt = (int)strlen(tar);
  if (nr <= 0 || nt <= 0) return allocMatrix(INTSXP, 0, 2);

  int k = nr / (edits + 1);
  if (k > 8) k = 8;
  if (k < 1) {
    SEXP m = PROTECT(allocMatrix(INTSXP, 1, 2));
    INTEGER(m)[0] = 1;
    INTEGER(m)[1] = nt;
    UNPROTECT(1);
    return m;
  }
  if (k > nt) return allocMatrix(INTSXP, 0, 2);

  int n_blocks = (nr - k) / k + 1;
  int needed = n_blocks - edits;
  if (needed <= 0) {
    SEXP m = PROTECT(allocMatrix(INTSXP, 1, 2));
    INTEGER(m)[0] = 1;
    INTEGER(m)[1] = nt;
    UNPROTECT(1);
    return m;
  }

  const void *vmax = vmaxget();
  /* Build a tiny 256-bucket index of the reference blocks keyed by first byte */
  int head[256];
  for (int c = 0; c < 256; c++) head[c] = -1;
  int *next_b = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  int *block_pos = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  int *block_hit = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  for (int b = 0; b < n_blocks; b++) {
    int bp = b * k;
    block_pos[b] = bp;
    block_hit[b] = 0;
    unsigned char ch = (unsigned char)ref[bp];
    next_b[b] = head[ch];
    head[ch] = b;
  }

  /* Single scan over target collecting merged per-block intervals */
  int *blk_last_lo = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  int *blk_last_hi = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  int *blk_has_cur = (int *)R_alloc((size_t)n_blocks, sizeof(int));
  for (int b = 0; b < n_blocks; b++) blk_has_cur[b] = 0;

  int ev_cap = 256, n_ev = 0;
  SeedEvt *evts = (SeedEvt *)R_alloc((size_t)ev_cap, sizeof(SeedEvt));

  int limit = nt - k;
  for (int t = 0; t <= limit; t++) {
    if ((t & 4095) == 0) R_CheckUserInterrupt();
    unsigned char ch = (unsigned char)tar[t];
    int b = head[ch];
    if (b < 0) continue;
    for (; b >= 0; b = next_b[b]) {
      if (memcmp(ref + block_pos[b], tar + t, (size_t)k) != 0) continue;
      block_hit[b] = 1;
      int off = t - block_pos[b] + 1; /* 1-based */
      int lo = off - edits; if (lo < 1) lo = 1;
      int hi = off + edits; if (hi > nt) hi = nt;
      if (lo > hi) continue;
      if (!blk_has_cur[b]) {
        blk_has_cur[b] = 1; blk_last_lo[b] = lo; blk_last_hi[b] = hi;
      } else if (lo <= blk_last_hi[b] + 1) {
        if (hi > blk_last_hi[b]) blk_last_hi[b] = hi;
      } else {
        if (n_ev + 2 > ev_cap) {
          int ncap = ev_cap * 2;
          SeedEvt *ne = (SeedEvt *)R_alloc((size_t)ncap, sizeof(SeedEvt));
          memcpy(ne, evts, (size_t)n_ev * sizeof(SeedEvt));
          evts = ne; ev_cap = ncap;
        }
        evts[n_ev].pos = blk_last_lo[b]; evts[n_ev].delta = 1; n_ev++;
        evts[n_ev].pos = blk_last_hi[b] + 1; evts[n_ev].delta = -1; n_ev++;
        blk_last_lo[b] = lo; blk_last_hi[b] = hi;
      }
    }
  }

  int total_hit_blocks = 0;
  for (int b = 0; b < n_blocks; b++) {
    total_hit_blocks += block_hit[b];
    if (blk_has_cur[b]) {
      if (n_ev + 2 > ev_cap) {
        int ncap = ev_cap * 2;
        SeedEvt *ne = (SeedEvt *)R_alloc((size_t)ncap, sizeof(SeedEvt));
        memcpy(ne, evts, (size_t)n_ev * sizeof(SeedEvt));
        evts = ne; ev_cap = ncap;
      }
      evts[n_ev].pos = blk_last_lo[b]; evts[n_ev].delta = 1; n_ev++;
      evts[n_ev].pos = blk_last_hi[b] + 1; evts[n_ev].delta = -1; n_ev++;
    }
  }
  if (total_hit_blocks < needed || n_ev == 0) {
    vmaxset(vmax);
    return allocMatrix(INTSXP, 0, 2);
  }

  qsort(evts, (size_t)n_ev, sizeof(SeedEvt), c_cmp_seed_evt);

  /* Sweep events and merge extended [lo, hi + nr + edits - 1] windows */
  int w_cap = 16, n_w = 0;
  int *w_lo = (int *)R_alloc((size_t)w_cap, sizeof(int));
  int *w_hi = (int *)R_alloc((size_t)w_cap, sizeof(int));
  int cnt = 0, in_sup = 0, sup_lo = 0;
  int i = 0;
  while (i < n_ev) {
    int p = evts[i].pos;
    while (i < n_ev && evts[i].pos == p) {
      cnt += evts[i].delta;
      i++;
    }
    int now_sup = (cnt >= needed);
    if (now_sup && !in_sup) {
      in_sup = 1; sup_lo = p;
    } else if (!now_sup && in_sup) {
      in_sup = 0;
      int lo = sup_lo;
      int hi = p - 1 + nr + edits - 1;
      if (hi > nt) hi = nt;
      if (n_w > 0 && lo <= w_hi[n_w - 1] + 1) {
        if (hi > w_hi[n_w - 1]) w_hi[n_w - 1] = hi;
      } else {
        if (n_w >= w_cap) {
          int ncap = w_cap * 2;
          int *nl = (int *)R_alloc((size_t)ncap, sizeof(int));
          int *nh = (int *)R_alloc((size_t)ncap, sizeof(int));
          memcpy(nl, w_lo, (size_t)n_w * sizeof(int));
          memcpy(nh, w_hi, (size_t)n_w * sizeof(int));
          w_lo = nl; w_hi = nh; w_cap = ncap;
        }
        w_lo[n_w] = lo; w_hi[n_w] = hi; n_w++;
      }
    }
  }

  SEXP ans = PROTECT(allocMatrix(INTSXP, n_w, 2));
  int *dst = INTEGER(ans);
  for (int r = 0; r < n_w; r++) {
    dst[r] = w_lo[r];
    dst[n_w + r] = w_hi[r];
  }
  vmaxset(vmax);
  UNPROTECT(1);
  return ans;
}
