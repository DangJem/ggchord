#include <R.h>
#include <Rinternals.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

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

typedef struct {
  int *motif_id;  /* 1-based motif index */
  int *start_pos; /* 1-based start position */
  int len;
  int cap;
} HitBuf;

static inline void hitbuf_push(HitBuf *hb, int mid, int pos) {
  if (hb->len == hb->cap) {
    int ncap = hb->cap ? hb->cap * 2 : 1024;
    hb->motif_id = (int *)realloc(hb->motif_id, (size_t)ncap * sizeof(int));
    hb->start_pos = (int *)realloc(hb->start_pos, (size_t)ncap * sizeof(int));
    hb->cap = ncap;
  }
  hb->motif_id[hb->len] = mid;
  hb->start_pos[hb->len] = pos;
  hb->len++;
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
  const char *seq_str = CHAR(STRING_ELT(s_search, 0));
  int L = (int)strlen(seq_str);
  int max_start = asInteger(s_max_start);
  if (max_start > L) max_start = L;
  int M = LENGTH(s_motifs);

  if (L <= 0 || M <= 0 || max_start <= 0) {
    SEXP out = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, allocVector(INTSXP, 0));
    SET_VECTOR_ELT(out, 1, allocVector(INTSXP, 0));
    UNPROTECT(1);
    return out;
  }

  /* Encode search sequence into 4-bit exact ACGT masks (0 for non-ACGT) */
  uint8_t *seq = (uint8_t *)malloc((size_t)L);
  int8_t *seq2 = (int8_t *)malloc((size_t)L);
  for (int i = 0; i < L; i++) {
    uint8_t mk = iupac_mask((unsigned char)seq_str[i]);
    int b2 = base_to_2bit(mk);
    seq[i] = (b2 >= 0) ? mk : 0;
    seq2[i] = (int8_t)b2;
  }

  /* Build 4-mer direct index (256 buckets) over sequence positions 0 .. L-4 */
  int *head4 = (int *)malloc(256 * sizeof(int));
  for (int b = 0; b < 256; b++) head4[b] = -1;
  int n4 = L >= 4 ? (L - 3) : 0;
  int *next4 = (int *)malloc((size_t)(n4 > 0 ? n4 : 1) * sizeof(int));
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
  int *head2 = (int *)malloc(16 * sizeof(int));
  for (int b = 0; b < 16; b++) head2[b] = -1;
  int n2 = L >= 2 ? (L - 1) : 0;
  int *next2 = (int *)malloc((size_t)(n2 > 0 ? n2 : 1) * sizeof(int));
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

  HitBuf hb = {NULL, NULL, 0, 0};
  uint8_t *pat = NULL;
  int pat_cap = 0;

  for (int mi = 0; mi < M; mi++) {
    const char *ms = CHAR(STRING_ELT(s_motifs, mi));
    int mlen = (int)strlen(ms);
    if (mlen <= 0 || mlen > L) continue;
    int lim = L - mlen + 1;
    if (lim > max_start) lim = max_start;
    if (lim <= 0) continue;

    if (mlen > pat_cap) {
      pat_cap = mlen + 64;
      pat = (uint8_t *)realloc(pat, (size_t)pat_cap);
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

  SEXP s_mid = PROTECT(allocVector(INTSXP, hb.len));
  SEXP s_pos = PROTECT(allocVector(INTSXP, hb.len));
  if (hb.len > 0) {
    memcpy(INTEGER(s_mid), hb.motif_id, (size_t)hb.len * sizeof(int));
    memcpy(INTEGER(s_pos), hb.start_pos, (size_t)hb.len * sizeof(int));
  }
  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, s_mid);
  SET_VECTOR_ELT(out, 1, s_pos);

  free(seq);
  free(seq2);
  free(head4);
  free(next4);
  free(head2);
  free(next2);
  if (pat) free(pat);
  if (hb.motif_id) free(hb.motif_id);
  if (hb.start_pos) free(hb.start_pos);

  UNPROTECT(3);
  return out;
}

/* =========================================================================
 * 2. Safe O(nr)-Memory Semi-Global Levenshtein DP
 *    Replaces utils::adist(reference, target, partial = TRUE, counts = TRUE)
 *    which crashes with TRE regcomp OOM on 10kb+ sequences.
 *    Returns integer vector of length 6: c(distance, ins, del, sub, first, last)
 *    with 1-based inclusive target offsets [first, last].
 * ========================================================================= */

typedef struct {
  int cost;
  int ins;
  int del;
  int sub;
  int start; /* 0-based target start index */
} DpCell;

SEXP c_semi_global_adist(SEXP s_ref, SEXP s_tar) {
  const char *ref = CHAR(STRING_ELT(s_ref, 0));
  const char *tar = CHAR(STRING_ELT(s_tar, 0));
  int nr = (int)strlen(ref);
  int nt = (int)strlen(tar);

  SEXP ans = PROTECT(allocVector(INTSXP, 6));
  int *out = INTEGER(ans);
  if (nr == 0) {
    out[0] = 0; out[1] = 0; out[2] = 0; out[3] = 0; out[4] = 1; out[5] = 0;
    UNPROTECT(1);
    return ans;
  }
  if (nt == 0) {
    out[0] = nr; out[1] = 0; out[2] = nr; out[3] = 0; out[4] = 1; out[5] = 0;
    UNPROTECT(1);
    return ans;
  }

  DpCell *prev = (DpCell *)malloc((size_t)(nr + 1) * sizeof(DpCell));
  DpCell *curr = (DpCell *)malloc((size_t)(nr + 1) * sizeof(DpCell));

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
      } else if (c_del <= c_ins) {
        curr[i].cost = c_del;
        curr[i].ins = curr[i - 1].ins;
        curr[i].del = curr[i - 1].del + 1;
        curr[i].sub = curr[i - 1].sub;
        curr[i].start = curr[i - 1].start;
      } else {
        curr[i].cost = c_ins;
        curr[i].ins = prev[i].ins + 1;
        curr[i].del = prev[i].del;
        curr[i].sub = prev[i].sub;
        curr[i].start = prev[i].start;
      }
    }

    if (curr[nr].cost < best.cost) {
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

  free(prev);
  free(curr);
  UNPROTECT(1);
  return ans;
}
