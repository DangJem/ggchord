#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <R_ext/Arith.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>

/* =========================================================================
 * 1. Exact Contour Contact & CSP Word Packer (ggchord_pack_contour_words)
 * ========================================================================= */

typedef struct {
  double bx, by, ex, ey;
  double xmin, xmax, ymin, ymax;
  double cost;
  double exmin, exmax, eymin, eymax; /* full envelope of box + leader segment */
} ContourCand;

static inline int c_seg_cross(double ax, double ay, double bx, double by,
                              double cx, double cy, double dx, double dy,
                              double tol) {
  double ux = bx - ax, uy = by - ay;
  double vx = dx - cx, vy = dy - cy;
  double l1 = sqrt(ux * ux + uy * uy);
  double l2 = sqrt(vx * vx + vy * vy);
  if (l1 <= 1e-12 || l2 <= 1e-12) return 0;
  double scale = l1 * l2;
  double eps = tol * (scale > 1.0 ? 1.0 : scale);
  double o1 = ux * (cy - ay) - uy * (cx - ax);
  double o2 = ux * (dy - ay) - uy * (dx - ax);
  double o3 = vx * (ay - cy) - vy * (ax - cx);
  double o4 = vx * (by - cy) - vy * (bx - cx);
  if (fabs(o1) <= eps && fabs(o2) <= eps && fabs(o3) <= eps && fabs(o4) <= eps) {
    double min_a = ax < bx ? ax : bx, max_a = ax > bx ? ax : bx;
    double min_b = cx < dx ? cx : dx, max_b = cx > dx ? cx : dx;
    double ox = (max_a < max_b ? max_a : max_b) - (min_a > min_b ? min_a : min_b);
    double min_ay = ay < by ? ay : by, max_ay = ay > by ? ay : by;
    double min_by = cy < dy ? cy : dy, max_by = cy > dy ? cy : dy;
    double oy = (max_ay < max_by ? max_ay : max_by) - (min_ay > min_by ? min_ay : min_by);
    double seps = 1e-6 * (l1 < l2 ? l1 : l2);
    return (ox > seps || oy > seps) ? 1 : 0;
  }
  double prod_tol = eps * eps;
  if (!(o1 * o2 < -prod_tol)) return 0;
  return (o3 * o4 < -prod_tol) ? 1 : 0;
}

/* Distinct callout paths must not occupy the same positive-length
 * segment or cross each other. Endpoint-only contact is permitted.
 * Both candidate solvers use the same physical contact predicate. */
SEXP c_callout_path_contacts(SEXP s_left, SEXP s_right) {
  int na = LENGTH(s_left) / 4, nb = LENGTH(s_right) / 4;
  if (LENGTH(s_left) % 4 || LENGTH(s_right) % 4)
    error("c_callout_path_contacts(): inconsistent path coordinates");
  const double *left = REAL(s_left), *right = REAL(s_right);
  SEXP ans = PROTECT(allocVector(LGLSXP, nb));
  for (int j = 0; j < nb; j++) {
    if ((j & 4095) == 0) R_CheckUserInterrupt();
    const double *b = right + (R_xlen_t)j * 4;
    int hit = 0, missing = 0;
    for (int i = 0; i < na && !hit; i++) {
      const double *a = left + (R_xlen_t)i * 4;
      if (!R_FINITE(a[0]) || !R_FINITE(a[1]) || !R_FINITE(a[2]) || !R_FINITE(a[3]) ||
          !R_FINITE(b[0]) || !R_FINITE(b[1]) || !R_FINITE(b[2]) || !R_FINITE(b[3])) {
        missing = 1;
        continue;
      }
      hit = c_seg_cross(a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3], 1e-10);
    }
    LOGICAL(ans)[j] = hit ? TRUE : (missing ? NA_LOGICAL : FALSE);
  }
  UNPROTECT(1);
  return ans;
}

static inline int c_perim_line_hits_box(double x, double y, double dx, double dy,
                                        double cx, double cy, double w, double h) {
  double hlo, hhi, vlo, vhi;
  double low_x = cx - w * 0.5;
  double high_x = cx + w * 0.5;
  if (fabs(dx) <= 1e-9) {
    if (x > low_x && x < high_x) {
      hlo = R_NegInf;
      hhi = R_PosInf;
    } else {
      return 0;
    }
  } else {
    double a = (low_x - x) / dx;
    double b = (high_x - x) / dx;
    if (a < b) { hlo = a; hhi = b; } else { hlo = b; hhi = a; }
  }

  double low_y = cy - h * 0.5;
  double high_y = cy + h * 0.5;
  if (fabs(dy) <= 1e-9) {
    if (y > low_y && y < high_y) {
      vlo = R_NegInf;
      vhi = R_PosInf;
    } else {
      return 0;
    }
  } else {
    double a = (low_y - y) / dy;
    double b = (high_y - y) / dy;
    if (a < b) { vlo = a; vhi = b; } else { vlo = b; vhi = a; }
  }

  double enter = 1e-5;
  if (hlo > enter) enter = hlo;
  if (vlo > enter) enter = vlo;
  double leave = 1.0 - 1e-5;
  if (hhi < leave) leave = hhi;
  if (vhi < leave) leave = vhi;
  return (enter + 1e-7 < leave) ? 1 : 0;
}

static inline int c_contour_contact_one(const ContourCand *a, const ContourCand *b,
                                        double padding, double clearance, double env_pad) {
  /* Conservative AABB broad-phase rejection */
  if (a->exmax + env_pad < b->exmin || b->exmax + env_pad < a->exmin ||
      a->eymax + env_pad < b->eymin || b->eymax + env_pad < a->eymin) {
    return 0;
  }
  int boxes = (a->xmin < b->xmax + padding && a->xmax > b->xmin - padding &&
               a->ymin < b->ymax + padding && a->ymax > b->ymin - padding) ? 1 : 0;
  int cross = c_seg_cross(a->bx, a->by, a->ex, a->ey,
                          b->bx, b->by, b->ex, b->ey, 1e-7);
  int h1 = c_perim_line_hits_box(a->bx, a->by, a->ex - a->bx, a->ey - a->by,
                                 (b->xmin + b->xmax) * 0.5, (b->ymin + b->ymax) * 0.5,
                                 (b->xmax - b->xmin) + 2.0 * clearance,
                                 (b->ymax - b->ymin) + 2.0 * clearance);
  int h2 = c_perim_line_hits_box(b->bx, b->by, b->ex - b->bx, b->ey - b->by,
                                 (a->xmin + a->xmax) * 0.5, (a->ymin + a->ymax) * 0.5,
                                 (a->xmax - a->xmin) + 2.0 * clearance,
                                 (a->ymax - a->ymin) + 2.0 * clearance);
  return 2 * boxes + cross + h1 + h2;
}

typedef struct {
  int n;
  const ContourCand *cands;
  const int *offsets;
  const int *counts;
  const double *marks_ex;
  const double *marks_ey;
  const double *marks_ux;
  const double *marks_uy;
  double padding;
  double clearance;
  double env_pad;
} PackCtx;

static int c_collisions_one(const PackCtx *ctx, int i, const ContourCand *trial,
                            const int *chosen, const unsigned char *omitted) {
  int total = 0;
  for (int j = 0; j < ctx->n; j++) {
    if (omitted ? omitted[j] : (j == i)) continue;
    const ContourCand *b = &ctx->cands[ctx->offsets[j] + chosen[j]];
    total += c_contour_contact_one(trial, b, ctx->padding, ctx->clearance, ctx->env_pad);
  }
  return total;
}

/* Stable insertion sort of indices 0..len-1 by primary double key (asc) and secondary int key (asc) */
static void c_stable_sort_di(int *idx, int len, const double *key1, const int *key2) {
  for (int a = 1; a < len; a++) {
    int cur = idx[a];
    double k1 = key1[cur];
    int k2 = key2 ? key2[cur] : cur;
    int b = a - 1;
    while (b >= 0) {
      int prev = idx[b];
      double pk1 = key1[prev];
      int pk2 = key2 ? key2[prev] : prev;
      if (pk1 > k1 || (pk1 == k1 && pk2 > k2)) {
        idx[b + 1] = prev;
        b--;
      } else {
        break;
      }
    }
    idx[b + 1] = cur;
  }
}

typedef struct {
  const PackCtx *ctx;
  int gsize;
  const int *group;        /* length gsize: word indices */
  int *open_pool;          /* concatenated candidate indices for open[0..gsize-1] */
  int *open_off;           /* length gsize + 1 */
  int *open_len;           /* length gsize */
  /* Pairwise cache: for each pair (a, b) with a < b, byte matrix of open_len[a] * open_len[b]
   * 0 = unknown, 1 = compatible (contact == 0), 2 = incompatible (contact > 0) */
  unsigned char **pair_mat;
  /* Reused filtered lists for each search depth, owned by the group arena. */
  int **scratch_open;
  int *scratch_len;
  int tried;
  int *picks;              /* output local indices in 0..open_len[j]-1 */
} CspCtx;

static inline int csp_compatible(CspCtx *csp, int a, int ia, int b, int ib) {
  if (a > b) {
    int t = a; a = b; b = t;
    t = ia; ia = ib; ib = t;
  }
  size_t pair_idx = (size_t)a * csp->gsize + b;
  int na = csp->open_len[a];
  int nb = csp->open_len[b];
  unsigned char *mat = csp->pair_mat[pair_idx];
  if (!mat) {
    size_t count = (size_t)na * (size_t)nb;
    mat = (unsigned char *)R_alloc(count, sizeof(unsigned char));
    memset(mat, 0, count);
    csp->pair_mat[pair_idx] = mat;
  }
  size_t pos = (size_t)ia * (size_t)nb + (size_t)ib;
  unsigned char cached = mat[pos];
  if (cached != 0) return cached == 1;
  int wa = csp->group[a];
  int wb = csp->group[b];
  int ca = csp->open_pool[csp->open_off[a] + ia];
  int cb = csp->open_pool[csp->open_off[b] + ib];
  const ContourCand *pa = &csp->ctx->cands[csp->ctx->offsets[wa] + ca];
  const ContourCand *pb = &csp->ctx->cands[csp->ctx->offsets[wb] + cb];
  int ok = (c_contour_contact_one(pa, pb, csp->ctx->padding, csp->ctx->clearance, csp->ctx->env_pad) == 0);
  mat[pos] = ok ? 1 : 2;
  return ok;
}

static int csp_fit(CspCtx *csp, int depth, int **cur_open, int *cur_len, unsigned char *avail) {
  int rem_count = 0;
  int best_j = -1;
  int best_len = 2147483647;
  for (int k = 0; k < csp->gsize; k++) {
    if (avail[k]) {
      rem_count++;
      if (cur_len[k] < best_len) {
        best_len = cur_len[k];
        best_j = k;
      }
    }
  }
  if (rem_count == 0) return 1;
  if (csp->tried >= 1500) return 0;
  if (best_len <= 0) return 0;

  int j = best_j;
  avail[j] = 0;

  /* Sibling branches reuse the same arrays. The original open list
   * bounds every filtered list for that word, regardless of the branch.
   * All scratch and pair matrices belong to the group's R allocation
   * arena and are reclaimed on an error or interrupt as well. */
  int **next_open = csp->scratch_open + (size_t)depth * csp->gsize;
  int *next_len = csp->scratch_len + (size_t)depth * csp->gsize;
  for (int k = 0; k < csp->gsize; k++) {
    if (avail[k] && next_open[k] == NULL)
      next_open[k] = (int *)R_alloc((size_t)csp->open_len[k], sizeof(int));
    next_len[k] = cur_len[k];
  }

  int solved = 0;
  int n_j = cur_len[j];
  int *list_j = cur_open[j];
  for (int iv = 0; iv < n_j; iv++) {
    int v_local = list_j[iv];
    csp->tried++;
    if ((csp->tried & 63) == 0) R_CheckUserInterrupt();
    int all_ok = 1;
    for (int k = 0; k < csp->gsize; k++) {
      if (!avail[k]) continue;
      int nk = cur_len[k];
      int *lk = cur_open[k];
      int *dst = next_open[k];
      int out_n = 0;
      for (int t = 0; t < nk; t++) {
        int u_local = lk[t];
        if (csp_compatible(csp, j, v_local, k, u_local)) {
          dst[out_n++] = u_local;
        }
      }
      next_len[k] = out_n;
      if (out_n == 0) {
        all_ok = 0;
        break;
      }
    }
    if (all_ok) {
      csp->picks[j] = csp->open_pool[csp->open_off[j] + v_local];
      if (csp_fit(csp, depth + 1, next_open, next_len, avail)) {
        solved = 1;
        break;
      }
    }
    if (csp->tried >= 1500) break;
  }

  avail[j] = 1;
  return solved;
}

static void run_pack_core(const PackCtx *ctx, int *chosen) {
  int n = ctx->n;
  /* Initial choice: closest to marks (ex, ey) */
  for (int i = 0; i < n; i++) {
    int off = ctx->offsets[i];
    int cnt = ctx->counts[i];
    int best = 0;
    double best_d = R_PosInf;
    double mex = ctx->marks_ex[i], mey = ctx->marks_ey[i];
    for (int j = 0; j < cnt; j++) {
      double dx = ctx->cands[off + j].ex - mex;
      double dy = ctx->cands[off + j].ey - mey;
      double d2 = dx * dx + dy * dy;
      if (d2 < best_d) {
        best_d = d2;
        best = j;
      }
    }
    chosen[i] = best;
  }

  double *neg_faults = (double *)R_alloc((size_t)n, sizeof(double));
  int *visit = (int *)R_alloc((size_t)n, sizeof(int));

  /* 5 greedy passes */
  for (int pass = 1; pass <= 5; pass++) {
    R_CheckUserInterrupt();
    int changed = 0;
    if (pass <= 3) {
      for (int i = 0; i < n; i++) {
        const ContourCand *p = &ctx->cands[ctx->offsets[i] + chosen[i]];
        neg_faults[i] = -(double)c_collisions_one(ctx, i, p, chosen, NULL);
        visit[i] = i;
      }
      c_stable_sort_di(visit, n, neg_faults, ctx->counts);
    } else if (pass % 2 == 0) {
      for (int i = 0; i < n; i++) visit[i] = i;
    } else {
      for (int i = 0; i < n; i++) visit[i] = n - 1 - i;
    }

    for (int vi = 0; vi < n; vi++) {
      int i = visit[vi];
      int off = ctx->offsets[i];
      int cnt = ctx->counts[i];
      int best = 0;
      double best_score = R_PosInf;
      for (int j = 0; j < cnt; j++) {
        const ContourCand *tr = &ctx->cands[off + j];
        int col = c_collisions_one(ctx, i, tr, chosen, NULL);
        double sc = 10000.0 * (double)col + tr->cost;
        if (sc < best_score) {
          best_score = sc;
          best = j;
        }
      }
      if (chosen[i] != best) {
        chosen[i] = best;
        changed = 1;
      }
    }
    if (!changed) break;
  }

  /* Group CSP backtracking for sizes 5, 8, 12, 18 */
  const int sizes[4] = {5, 8, 12, 18};
  int *bad_list = (int *)R_alloc((size_t)n, sizeof(int));
  double *ang_dist = (double *)R_alloc((size_t)n, sizeof(double));
  int *ord_idx = (int *)R_alloc((size_t)n, sizeof(int));
  int *group = (int *)R_alloc((size_t)n, sizeof(int));
  unsigned char *in_group = (unsigned char *)R_alloc((size_t)n, sizeof(unsigned char));
  unsigned char *hit_arr = (unsigned char *)R_alloc((size_t)n, sizeof(unsigned char));

  for (int si = 0; si < 4; si++) {
    R_CheckUserInterrupt();
    int gtarget = sizes[si];
    int n_bad = 0;
    for (int i = 0; i < n; i++) {
      const ContourCand *p = &ctx->cands[ctx->offsets[i] + chosen[i]];
      if (c_collisions_one(ctx, i, p, chosen, NULL) > 0) {
        bad_list[n_bad++] = i;
      }
    }
    if (n_bad == 0) break;

    for (int bi = 0; bi < n_bad; bi++) {
      int i = bad_list[bi];
      const ContourCand *pi = &ctx->cands[ctx->offsets[i] + chosen[i]];
      int any_hit = 0;
      for (int k = 0; k < n; k++) {
        if (k == i) { hit_arr[k] = 0; continue; }
        const ContourCand *pk = &ctx->cands[ctx->offsets[k] + chosen[k]];
        if (c_contour_contact_one(pi, pk, ctx->padding, ctx->clearance, ctx->env_pad) > 0) {
          hit_arr[k] = 1;
          any_hit = 1;
        } else {
          hit_arr[k] = 0;
        }
      }
      if (!any_hit) continue;

      double uxi = ctx->marks_ux[i], uyi = ctx->marks_uy[i];
      for (int k = 0; k < n; k++) {
        double yv = uxi * ctx->marks_uy[k] - uyi * ctx->marks_ux[k];
        double xv = uxi * ctx->marks_ux[k] + uyi * ctx->marks_uy[k];
        ang_dist[k] = fabs(atan2(yv, xv));
        ord_idx[k] = k;
      }
      c_stable_sort_di(ord_idx, n, ang_dist, NULL);

      memset(in_group, 0, (size_t)n);
      int gsize = 0;
      int take = gtarget < n ? gtarget : n;
      for (int t = 0; t < take; t++) {
        int w = ord_idx[t];
        if (!in_group[w]) {
          in_group[w] = 1;
          group[gsize++] = w;
        }
      }
      for (int k = 0; k < n; k++) {
        if (hit_arr[k] && !in_group[k]) {
          in_group[k] = 1;
          group[gsize++] = k;
        }
      }

      /* Build open candidate lists for each word in group (arena-freed per iteration) */
      const void *vmax_g = vmaxget();
      int total_open_cap = 0;
      for (int j = 0; j < gsize; j++) total_open_cap += ctx->counts[group[j]];
      int *open_pool = (int *)R_alloc((size_t)(total_open_cap > 0 ? total_open_cap : 1), sizeof(int));
      int *open_off = (int *)R_alloc((size_t)(gsize + 1), sizeof(int));
      int *open_len = (int *)R_alloc((size_t)gsize, sizeof(int));
      int any_empty = 0;
      int pos_pool = 0;

      for (int j = 0; j < gsize; j++) {
        int w = group[j];
        int off = ctx->offsets[w];
        int cnt = ctx->counts[w];
        open_off[j] = pos_pool;
        int n_ok = 0;
        int *tmp_idx = (int *)R_alloc((size_t)(cnt > 0 ? cnt : 1), sizeof(int));
        double *tmp_cost = (double *)R_alloc((size_t)(cnt > 0 ? cnt : 1), sizeof(double));
        for (int c = 0; c < cnt; c++) {
          const ContourCand *tr = &ctx->cands[off + c];
          if (tr->cost < 10000.0 && c_collisions_one(ctx, w, tr, chosen, in_group) == 0) {
            tmp_idx[n_ok] = c;
            tmp_cost[n_ok] = tr->cost;
            n_ok++;
          }
        }
        if (n_ok == 0) {
          open_len[j] = 0;
          any_empty = 1;
          break;
        }
        /* Stable sort by cost */
        int *local_ord = (int *)R_alloc((size_t)n_ok, sizeof(int));
        for (int t = 0; t < n_ok; t++) local_ord[t] = t;
        c_stable_sort_di(local_ord, n_ok, tmp_cost, NULL);
        for (int t = 0; t < n_ok; t++) {
          open_pool[pos_pool++] = tmp_idx[local_ord[t]];
        }
        open_len[j] = n_ok;
      }
      open_off[gsize] = pos_pool;

      if (!any_empty) {
        CspCtx csp;
        csp.ctx = ctx;
        csp.gsize = gsize;
        csp.group = group;
        csp.open_pool = open_pool;
        csp.open_off = open_off;
        csp.open_len = open_len;
        size_t slots = (size_t)gsize * gsize;
        csp.pair_mat = (unsigned char **)R_alloc(slots, sizeof(unsigned char *));
        csp.scratch_open = (int **)R_alloc(slots, sizeof(int *));
        csp.scratch_len = (int *)R_alloc(slots, sizeof(int));
        for (size_t k = 0; k < slots; k++) {
          csp.pair_mat[k] = NULL;
          csp.scratch_open[k] = NULL;
        }
        csp.tried = 0;
        csp.picks = (int *)R_alloc((size_t)gsize, sizeof(int));

        int **init_open = (int **)R_alloc((size_t)gsize, sizeof(int *));
        int *init_len = (int *)R_alloc((size_t)gsize, sizeof(int));
        unsigned char *avail = (unsigned char *)R_alloc((size_t)gsize, sizeof(unsigned char));
        for (int j = 0; j < gsize; j++) {
          init_len[j] = open_len[j];
          init_open[j] = (int *)R_alloc((size_t)open_len[j], sizeof(int));
          for (int t = 0; t < open_len[j]; t++) init_open[j][t] = t;
          avail[j] = 1;
        }

        if (csp_fit(&csp, 0, init_open, init_len, avail)) {
          for (int j = 0; j < gsize; j++) {
            chosen[group[j]] = csp.picks[j];
          }
        }

      }

      vmaxset(vmax_g);
    }
  }
}

static int c_actual_contacts(const PackCtx *ctx, const int *chosen) {
  int sum = 0;
  for (int i = 1; i < ctx->n; i++) {
    const ContourCand *pi = &ctx->cands[ctx->offsets[i] + chosen[i]];
    for (int j = 0; j < i; j++) {
      const ContourCand *pj = &ctx->cands[ctx->offsets[j] + chosen[j]];
      sum += c_contour_contact_one(pi, pj, 0.0, 0.0, 0.0);
    }
  }
  return sum;
}

SEXP c_pack_contour_words(SEXP s_offsets, SEXP s_bx, SEXP s_by, SEXP s_ex, SEXP s_ey,
                          SEXP s_xmin, SEXP s_xmax, SEXP s_ymin, SEXP s_ymax, SEXP s_cost,
                          SEXP s_mex, SEXP s_mey, SEXP s_mux, SEXP s_muy, SEXP s_compact) {
  int n = LENGTH(s_mex);
  int total = LENGTH(s_bx);
  int compact = asLogical(s_compact) == TRUE;
  if (n <= 0) return allocVector(INTSXP, 0);
  if (LENGTH(s_offsets) != n + 1) Rf_error("c_pack_contour_words(): invalid offsets length");
  if (LENGTH(s_by) != total || LENGTH(s_ex) != total || LENGTH(s_ey) != total ||
      LENGTH(s_xmin) != total || LENGTH(s_xmax) != total ||
      LENGTH(s_ymin) != total || LENGTH(s_ymax) != total || LENGTH(s_cost) != total ||
      LENGTH(s_mey) != n || LENGTH(s_mux) != n || LENGTH(s_muy) != n)
    error("c_pack_contour_words(): inconsistent candidate geometry lengths");
  const int *offsets = INTEGER(s_offsets);
  for (int i = 0; i < n; i++) {
    if (offsets[i] == NA_INTEGER || offsets[i + 1] == NA_INTEGER ||
        offsets[i] < 0 || offsets[i + 1] < offsets[i] || offsets[i + 1] > total) {
      Rf_error("c_pack_contour_words(): invalid offsets range");
    }
  }
  const double *bx = REAL(s_bx), *by = REAL(s_by);
  const double *ex = REAL(s_ex), *ey = REAL(s_ey);
  const double *xmin = REAL(s_xmin), *xmax = REAL(s_xmax);
  const double *ymin = REAL(s_ymin), *ymax = REAL(s_ymax);
  const double *cost = REAL(s_cost);

  ContourCand *cands = (ContourCand *)R_alloc((size_t)(total > 0 ? total : 1), sizeof(ContourCand));
  for (int k = 0; k < total; k++) {
    cands[k].bx = bx[k]; cands[k].by = by[k];
    cands[k].ex = ex[k]; cands[k].ey = ey[k];
    cands[k].xmin = xmin[k]; cands[k].xmax = xmax[k];
    cands[k].ymin = ymin[k]; cands[k].ymax = ymax[k];
    cands[k].cost = cost[k];
    double xlo = bx[k] < ex[k] ? bx[k] : ex[k];
    if (xmin[k] < xlo) xlo = xmin[k];
    double xhi = bx[k] > ex[k] ? bx[k] : ex[k];
    if (xmax[k] > xhi) xhi = xmax[k];
    double ylo = by[k] < ey[k] ? by[k] : ey[k];
    if (ymin[k] < ylo) ylo = ymin[k];
    double yhi = by[k] > ey[k] ? by[k] : ey[k];
    if (ymax[k] > yhi) yhi = ymax[k];
    cands[k].exmin = xlo; cands[k].exmax = xhi;
    cands[k].eymin = ylo; cands[k].eymax = yhi;
  }

  int *counts = (int *)R_alloc((size_t)(n > 0 ? n : 1), sizeof(int));
  for (int i = 0; i < n; i++) {
    counts[i] = offsets[i + 1] - offsets[i];
    if (counts[i] <= 0) Rf_error("c_pack_contour_words(): empty candidate list for word %d", i + 1);
  }

  PackCtx ctx;
  ctx.n = n;
  ctx.cands = cands;
  ctx.offsets = offsets;
  ctx.counts = counts;
  ctx.marks_ex = REAL(s_mex);
  ctx.marks_ey = REAL(s_mey);
  ctx.marks_ux = REAL(s_mux);
  ctx.marks_uy = REAL(s_muy);
  ctx.padding = compact ? 0.22 : 0.60;
  ctx.clearance = compact ? 0.0 : 0.16;
  ctx.env_pad = ctx.padding > ctx.clearance ? ctx.padding : ctx.clearance;
  ctx.env_pad += 1e-6;

  int *chosen = (int *)R_alloc((size_t)(n > 0 ? n : 1), sizeof(int));
  if (n > 0) run_pack_core(&ctx, chosen);

  if (!compact && n > 0) {
    int any_fault = 0;
    for (int i = 0; i < n; i++) {
      const ContourCand *p = &cands[offsets[i] + chosen[i]];
      if (c_collisions_one(&ctx, i, p, chosen, NULL) > 0) {
        any_fault = 1;
        break;
      }
    }
    if (any_fault) {
      PackCtx alt_ctx = ctx;
      alt_ctx.padding = 0.22;
      alt_ctx.clearance = 0.0;
      alt_ctx.env_pad = 0.22 + 1e-6;
      int *alt_chosen = (int *)R_alloc((size_t)n, sizeof(int));
      run_pack_core(&alt_ctx, alt_chosen);
      if (c_actual_contacts(&ctx, alt_chosen) < c_actual_contacts(&ctx, chosen)) {
        memcpy(chosen, alt_chosen, (size_t)n * sizeof(int));
      }
    }
  }

  SEXP ans = PROTECT(allocVector(INTSXP, n));
  int *out = INTEGER(ans);
  for (int i = 0; i < n; i++) out[i] = chosen[i] + 1; /* 1-based for R */

  UNPROTECT(1);
  return ans;
}

/* =========================================================================
 * 2. Route Target Blocking & Visibility-Graph Dijkstra (fusion-routing.R)
 * ========================================================================= */

static inline int c_route_one_blocked(double ax, double ay, double tx, double ty,
                                      int nb, const double *bxmin, const double *bxmax,
                                      const double *bymin, const double *bymax,
                                      int nl, const double *lx1, const double *ly1,
                                      const double *lx2, const double *ly2,
                                      double tol) {
  double rx = tx - ax, ry = ty - ay;
  double seg_xmin = ax < tx ? ax : tx;
  double seg_xmax = ax > tx ? ax : tx;
  double seg_ymin = ay < ty ? ay : ty;
  double seg_ymax = ay > ty ? ay : ty;
  int move_x = fabs(rx) >= 1e-12;
  int move_y = fabs(ry) >= 1e-12;

  for (int j = 0; j < nb; j++) {
    double lo_x = bxmin[j] + tol;
    double hi_x = bxmax[j] - tol;
    if (seg_xmax < lo_x || seg_xmin > hi_x) continue;
    double lo_y = bymin[j] + tol;
    double hi_y = bymax[j] - tol;
    if (seg_ymax < lo_y || seg_ymin > hi_y) continue;

    double enter = 0.0, leave = 1.0;
    if (move_x) {
      double t1 = (lo_x - ax) / rx;
      double t2 = (hi_x - ax) / rx;
      if (t1 < t2) {
        if (t1 > enter) enter = t1;
        if (t2 < leave) leave = t2;
      } else {
        if (t2 > enter) enter = t2;
        if (t1 < leave) leave = t1;
      }
    } else if (ax <= lo_x || ax >= hi_x) {
      continue;
    }
    if (enter >= leave || leave <= 0.0 || enter >= 1.0) continue;

    if (move_y) {
      double t1 = (lo_y - ay) / ry;
      double t2 = (hi_y - ay) / ry;
      if (t1 < t2) {
        if (t1 > enter) enter = t1;
        if (t2 < leave) leave = t2;
      } else {
        if (t2 > enter) enter = t2;
        if (t1 < leave) leave = t1;
      }
    } else if (ay <= lo_y || ay >= hi_y) {
      continue;
    }
    if (enter < leave && leave > 0.0 && enter < 1.0) return 1;
  }

  for (int j = 0; j < nl; j++) {
    double x1 = lx1[j], y1 = ly1[j], x2 = lx2[j], y2 = ly2[j];
    double lxmin = x1 < x2 ? x1 : x2;
    double lxmax = x1 > x2 ? x1 : x2;
    if (seg_xmax < lxmin - tol || seg_xmin > lxmax + tol) continue;
    double lymin = y1 < y2 ? y1 : y2;
    double lymax = y1 > y2 ? y1 : y2;
    if (seg_ymax < lymin - tol || seg_ymin > lymax + tol) continue;

    double sx = x2 - x1, sy = y2 - y1;
    double den = rx * sy - ry * sx;
    if (!R_FINITE(den) || fabs(den) <= 1e-9) continue;
    double qx = x1 - ax, qy = y1 - ay;
    double t = (qx * sy - qy * sx) / den;
    if (!(t > 1e-9 && t < 1.0 - 1e-9)) continue;
    double u = (ry * qx - rx * qy) / den;
    if (u > 1e-9 && u < 1.0 - 1e-9) return 1;
  }
  return 0;
}

SEXP c_route_targets_blocked(SEXP s_ax, SEXP s_ay, SEXP s_tx, SEXP s_ty,
                             SEXP s_bxmin, SEXP s_bxmax, SEXP s_bymin, SEXP s_bymax,
                             SEXP s_lx1, SEXP s_ly1, SEXP s_lx2, SEXP s_ly2,
                             SEXP s_tol) {
  int n = LENGTH(s_tx);
  int nb = LENGTH(s_bxmin);
  int nl = LENGTH(s_lx1);
  double ax = asReal(s_ax), ay = asReal(s_ay), tol = asReal(s_tol);
  const double *tx = REAL(s_tx), *ty = REAL(s_ty);
  const double *bxmin = nb ? REAL(s_bxmin) : NULL;
  const double *bxmax = nb ? REAL(s_bxmax) : NULL;
  const double *bymin = nb ? REAL(s_bymin) : NULL;
  const double *bymax = nb ? REAL(s_bymax) : NULL;
  const double *lx1 = nl ? REAL(s_lx1) : NULL;
  const double *ly1 = nl ? REAL(s_ly1) : NULL;
  const double *lx2 = nl ? REAL(s_lx2) : NULL;
  const double *ly2 = nl ? REAL(s_ly2) : NULL;

  SEXP ans = PROTECT(allocVector(LGLSXP, n));
  int *out = LOGICAL(ans);
  for (int i = 0; i < n; i++) {
    out[i] = c_route_one_blocked(ax, ay, tx[i], ty[i],
                                 nb, bxmin, bxmax, bymin, bymax,
                                 nl, lx1, ly1, lx2, ly2, tol);
  }
  UNPROTECT(1);
  return ans;
}

SEXP c_route_shortest_dijkstra(SEXP s_nx, SEXP s_ny,
                               SEXP s_bxmin, SEXP s_bxmax, SEXP s_bymin, SEXP s_bymax,
                               SEXP s_lx1, SEXP s_ly1, SEXP s_lx2, SEXP s_ly2,
                               SEXP s_tol) {
  int nn = LENGTH(s_nx);
  if (nn < 2) return allocVector(INTSXP, 0);
  int nb = LENGTH(s_bxmin);
  int nl = LENGTH(s_lx1);
  double tol = asReal(s_tol);
  const double *nx = REAL(s_nx), *ny = REAL(s_ny);
  const double *bxmin = nb ? REAL(s_bxmin) : NULL;
  const double *bxmax = nb ? REAL(s_bxmax) : NULL;
  const double *bymin = nb ? REAL(s_bymin) : NULL;
  const double *bymax = nb ? REAL(s_bymax) : NULL;
  const double *lx1 = nl ? REAL(s_lx1) : NULL;
  const double *ly1 = nl ? REAL(s_ly1) : NULL;
  const double *lx2 = nl ? REAL(s_lx2) : NULL;
  const double *ly2 = nl ? REAL(s_ly2) : NULL;

  double max_abs = 1.0;
  double *remaining = (double *)R_alloc((size_t)nn, sizeof(double));
  double ex = nx[1], ey = ny[1];
  for (int i = 0; i < nn; i++) {
    double axv = fabs(nx[i]), ayv = fabs(ny[i]);
    if (axv > max_abs) max_abs = axv;
    if (ayv > max_abs) max_abs = ayv;
    double dx = nx[i] - ex, dy = ny[i] - ey;
    remaining[i] = sqrt(dx * dx + dy * dy);
  }
  double slack = 64.0 * DBL_EPSILON * max_abs * (double)nn;

  double *dist = (double *)R_alloc((size_t)nn, sizeof(double));
  int *prev = (int *)R_alloc((size_t)nn, sizeof(int));
  unsigned char *vis = (unsigned char *)R_alloc((size_t)nn, sizeof(unsigned char));
  memset(vis, 0, (size_t)nn);
  for (int i = 0; i < nn; i++) { dist[i] = R_PosInf; prev[i] = -1; }
  dist[0] = 0.0;

  for (int step = 0; step < nn; step++) {
    if ((step & 63) == 0) R_CheckUserInterrupt();
    int at = -1;
    double best_d = R_PosInf;
    for (int i = 0; i < nn; i++) {
      if (!vis[i] && dist[i] < best_d) {
        best_d = dist[i];
        at = i;
      }
    }
    if (at < 0 || !R_FINITE(best_d)) break;
    if (at == 1) break;
    vis[at] = 1;
    double ax = nx[at], ay = ny[at];
    int has_goal = R_FINITE(dist[1]);
    double goal_bound = dist[1] + slack;

    for (int j = 0; j < nn; j++) {
      if (vis[j]) continue;
      double dx = nx[j] - ax, dy = ny[j] - ay;
      double c = sqrt(dx * dx + dy * dy);
      double cand = best_d + c;
      if (!(cand < dist[j])) continue;
      if (has_goal && !(cand + remaining[j] <= goal_bound)) continue;
      if (!c_route_one_blocked(ax, ay, nx[j], ny[j],
                               nb, bxmin, bxmax, bymin, bymax,
                               nl, lx1, ly1, lx2, ly2, tol)) {
        dist[j] = cand;
        prev[j] = at;
        if (j == 1) {
          has_goal = 1;
          goal_bound = cand + slack;
        }
      }
    }
  }

  SEXP ans;
  if (!R_FINITE(dist[1])) {
    ans = PROTECT(allocVector(INTSXP, 0));
  } else {
    int *path = (int *)R_alloc((size_t)nn, sizeof(int));
    int len = 0;
    int cur = 1;
    while (cur != 0 && cur >= 0 && len < nn) {
      path[len++] = cur + 1;
      cur = prev[cur];
    }
    path[len++] = 1;
    ans = PROTECT(allocVector(INTSXP, len));
    int *out = INTEGER(ans);
    for (int k = 0; k < len; k++) out[k] = path[len - 1 - k];
  }

  UNPROTECT(1);
  return ans;
}

/* =========================================================================
 * 3. SAT Oriented Box Pair Overlap & Box vs Polygon Feature Overlap
 * ========================================================================= */

SEXP c_box_pairs_overlap(SEXP s_cxmin, SEXP s_cxmax, SEXP s_cymin, SEXP s_cymax,
                         SEXP s_ccx, SEXP s_ccy, SEXP s_cang, SEXP s_cow, SEXP s_coh,
                         SEXP s_oxmin, SEXP s_oxmax, SEXP s_oymin, SEXP s_oymax,
                         SEXP s_ocx, SEXP s_ocy, SEXP s_oang, SEXP s_oow, SEXP s_ooh,
                         SEXP s_i, SEXP s_j, SEXP s_tol) {
  int nj = LENGTH(s_j);
  int ni = LENGTH(s_i);
  int nc = LENGTH(s_cxmin);
  int no = LENGTH(s_oxmin);
  int scalar_i = (ni == 1);
  if (LENGTH(s_cxmax) != nc || LENGTH(s_cymin) != nc || LENGTH(s_cymax) != nc ||
      LENGTH(s_ccx) != nc || LENGTH(s_ccy) != nc || LENGTH(s_cang) != nc ||
      LENGTH(s_cow) != nc || LENGTH(s_coh) != nc ||
      LENGTH(s_oxmax) != no || LENGTH(s_oymin) != no || LENGTH(s_oymax) != no ||
      LENGTH(s_ocx) != no || LENGTH(s_ocy) != no || LENGTH(s_oang) != no ||
      LENGTH(s_oow) != no || LENGTH(s_ooh) != no)
    error("c_box_pairs_overlap(): inconsistent box geometry lengths");
  double tol = asReal(s_tol);
  const int *ii = INTEGER(s_i);
  const int *jj = INTEGER(s_j);

  const double *cxmin = REAL(s_cxmin), *cxmax = REAL(s_cxmax);
  const double *cymin = REAL(s_cymin), *cymax = REAL(s_cymax);
  const double *ccx = REAL(s_ccx), *ccy = REAL(s_ccy);
  const double *cang = REAL(s_cang), *cow = REAL(s_cow), *coh = REAL(s_coh);

  const double *oxmin = REAL(s_oxmin), *oxmax = REAL(s_oxmax);
  const double *oymin = REAL(s_oymin), *oymax = REAL(s_oymax);
  const double *ocx = REAL(s_ocx), *ocy = REAL(s_ocy);
  const double *oang = REAL(s_oang), *oow = REAL(s_oow), *ooh = REAL(s_ooh);

  SEXP ans = PROTECT(allocVector(LGLSXP, nj));
  int *out = LOGICAL(ans);

  int sidx = 0;
  if (scalar_i && nj > 0) {
    if (ii[0] < 1 || ii[0] > nc)
      error("c_box_pairs_overlap(): index i out of bounds");
    sidx = ii[0] - 1;
  }
  double s_ca = 0.0, s_sa = 0.0, s_ac = 0.0, s_aw = 0.0, s_ah = 0.0;
  double s_x0 = 0.0, s_x1 = 0.0, s_y0 = 0.0, s_y1 = 0.0, s_cx = 0.0, s_cy = 0.0;
  if (scalar_i && nj > 0) {
    s_x0 = cxmin[sidx]; s_x1 = cxmax[sidx]; s_y0 = cymin[sidx]; s_y1 = cymax[sidx];
    s_cx = ccx[sidx]; s_cy = ccy[sidx];
    double ang = cang[sidx];
    s_ca = cos(ang); s_sa = sin(ang);
    s_ac = s_ca * s_ca + s_sa * s_sa;
    s_aw = cow[sidx] * 0.5; s_ah = coh[sidx] * 0.5;
  }

  for (int k = 0; k < nj; k++) {
    int bj = jj[k];
    if (bj == NA_INTEGER || bj < 1 || bj > no) {
      out[k] = NA_LOGICAL;
      continue;
    }
    int b = bj - 1;
    double ax0, ax1, ay0, ay1;
    int a;
    if (scalar_i) {
      ax0 = s_x0; ax1 = s_x1; ay0 = s_y0; ay1 = s_y1;
      a = sidx;
    } else {
      if (k >= ni || ii[k] == NA_INTEGER || ii[k] < 1 || ii[k] > nc) {
        out[k] = NA_LOGICAL;
        continue;
      }
      a = ii[k] - 1;
      ax0 = cxmin[a]; ax1 = cxmax[a]; ay0 = cymin[a]; ay1 = cymax[a];
    }
    if (!(ax0 < oxmax[b] - tol && ax1 > oxmin[b] + tol &&
          ay0 < oymax[b] - tol && ay1 > oymin[b] + tol)) {
      out[k] = 0;
      continue;
    }
    double ca, sa, ac, aw, ah, x, y;
    if (scalar_i) {
      ca = s_ca; sa = s_sa; ac = s_ac; aw = s_aw; ah = s_ah;
      x = ocx[b] - s_cx; y = ocy[b] - s_cy;
    } else {
      double ang = cang[a];
      ca = cos(ang); sa = sin(ang); ac = ca * ca + sa * sa;
      aw = cow[a] * 0.5; ah = coh[a] * 0.5;
      x = ocx[b] - ccx[a]; y = ocy[b] - ccy[a];
    }
    double cb = cos(oang[b]), sb = sin(oang[b]);
    double bc = cb * cb + sb * sb;
    double bw = oow[b] * 0.5, bh = ooh[b] * 0.5;
    double par = fabs(ca * cb + sa * sb);
    double perp = fabs(sa * cb - ca * sb);
    int hit = (fabs(x * ca + y * sa) < aw * ac + bw * par + bh * perp - tol) &&
              (fabs(-x * sa + y * ca) < ah * ac + bw * perp + bh * par - tol) &&
              (fabs(x * cb + y * sb) < aw * par + ah * perp + bw * bc - tol) &&
              (fabs(-x * sb + y * cb) < aw * perp + ah * par + bh * bc - tol);
    out[k] = hit ? 1 : 0;
  }

  UNPROTECT(1);
  return ans;
}

static inline int c_pip(double x, double y, int n, const double *px, const double *py) {
  if (n < 3) return 0;
  int inside = 0;
  int prev = n - 1;
  for (int i = 0; i < n; i++) {
    double yi = py[i], yp = py[prev];
    if ((yi > y) != (yp > y)) {
      double ex = (px[prev] - px[i]) * (y - yi) / (yp - yi) + px[i];
      if (x < ex) inside ^= 1;
    }
    prev = i;
  }
  return inside;
}

static int c_box_feature_contact(int n, const double *px, const double *py,
    double tol, int bounds_checked, double bxmin, double bxmax, double bymin, double bymax,
    double cx, double cy, double ang, double hw, double hh) {
  if (n < 3) return 0;
  if (!bounds_checked) {
    double pxmin = px[0], pxmax = px[0], pymin = py[0], pymax = py[0];
    for (int i = 1; i < n; i++) {
      if (px[i] < pxmin) pxmin = px[i];
      if (px[i] > pxmax) pxmax = px[i];
      if (py[i] < pymin) pymin = py[i];
      if (py[i] > pymax) pymax = py[i];
    }
    if (bxmax < pxmin - tol || bxmin > pxmax + tol ||
        bymax < pymin - tol || bymin > pymax + tol) {
      return 0;
    }
  }

  double ca = cos(ang), sa = sin(ang);
  double hwt = hw + tol, hht = hh + tol;

  for (int i = 0; i < n; i++) {
    double dx = px[i] - cx, dy = py[i] - cy;
    double lx = dx * ca + dy * sa;
    double ly = -dx * sa + dy * ca;
    if (fabs(lx) <= hwt && fabs(ly) <= hht) return 1;
  }

  double cxs[5], cys[5];
  static const double s1[4] = {-1.0, -1.0, 1.0, 1.0};
  static const double s2[4] = {-1.0, 1.0, 1.0, -1.0};
  for (int k = 0; k < 4; k++) {
    cxs[k] = cx + s1[k] * hw * ca - s2[k] * hh * sa;
    cys[k] = cy + s1[k] * hw * sa + s2[k] * hh * ca;
    if (c_pip(cxs[k], cys[k], n, px, py)) return 1;
  }
  if (c_pip(cx, cy, n, px, py)) return 1;
  cxs[4] = cxs[0]; cys[4] = cys[0];

  for (int k = 0; k < 4; k++) {
    double sx = cxs[k], sy = cys[k];
    double stx = cxs[k + 1] - sx, sty = cys[k + 1] - sy;
    for (int i = 0; i < n; i++) {
      int j = (i + 1 == n) ? 0 : (i + 1);
      double ex = px[j] - px[i], ey = py[j] - py[i];
      double den = stx * ey - sty * ex;
      if (fabs(den) <= tol) continue;
      double dx = px[i] - sx, dy = py[i] - sy;
      double ab = (dx * ey - dy * ex) / den;
      if (ab >= -tol && ab <= 1.0 + tol) {
        double ap = (dx * sty - dy * stx) / den;
        if (ap >= -tol && ap <= 1.0 + tol) return 1;
      }
    }
  }
  return 0;
}

SEXP c_box_overlaps_feature(SEXP s_xmin, SEXP s_xmax, SEXP s_ymin, SEXP s_ymax,
                            SEXP s_cx, SEXP s_cy, SEXP s_angle, SEXP s_ow, SEXP s_oh,
                            SEXP s_px, SEXP s_py, SEXP s_tol, SEXP s_bounds_checked) {
  if (LENGTH(s_px) != LENGTH(s_py))
    error("c_box_overlaps_feature(): inconsistent polygon lengths");
  return ScalarLogical(c_box_feature_contact(LENGTH(s_px), REAL(s_px), REAL(s_py),
    asReal(s_tol), asLogical(s_bounds_checked) == TRUE,
    asReal(s_xmin), asReal(s_xmax), asReal(s_ymin), asReal(s_ymax),
    asReal(s_cx), asReal(s_cy), asReal(s_angle), asReal(s_ow) * .5, asReal(s_oh) * .5));
}

/* Each pair has passed the enclosing R bulk bounding-box filter. Use the
 * same exact glyph/feature predicate without scalar R data-frame slicing. */
SEXP c_boxes_overlap_features(SEXP s_boxes, SEXP s_px, SEXP s_py,
    SEXP s_i, SEXP s_j, SEXP s_tol) {
  const double *boxes = REAL(s_boxes);
  int nb = LENGTH(s_boxes) / 9;
  int np = LENGTH(s_px), n = LENGTH(s_i);
  const int *ii = INTEGER(s_i), *jj = INTEGER(s_j);
  double tol = asReal(s_tol);
  if (LENGTH(s_boxes) % 9 || LENGTH(s_py) != np || LENGTH(s_j) != n)
    error("c_boxes_overlap_features(): inconsistent pair inputs");
  for (int k = 0; k < n; k++) {
    if (ii[k] < 1 || ii[k] > nb || jj[k] < 1 || jj[k] > np)
      error("c_boxes_overlap_features(): invalid pair index");
    int i = ii[k] - 1, j = jj[k] - 1;
    SEXP px = VECTOR_ELT(s_px, j), py = VECTOR_ELT(s_py, j);
    if (LENGTH(px) != LENGTH(py)) error("c_boxes_overlap_features(): invalid polygon");
    if (c_box_feature_contact(LENGTH(px), REAL(px), REAL(py), tol, 1,
      boxes[i], boxes[i + nb], boxes[i + 2 * nb], boxes[i + 3 * nb],
      boxes[i + 4 * nb], boxes[i + 5 * nb], boxes[i + 6 * nb],
      boxes[i + 7 * nb] * .5, boxes[i + 8 * nb] * .5))
      return ScalarLogical(1);
  }
  return ScalarLogical(0);
}

/* Test the inexpensive representative glyphs of each arc trial against
 * fixed body polygons before materialising its complete label geometry.
 * Both broad and narrow phases use the ordinary feature-contact predicate. */
SEXP c_arc_slots_body_hits(SEXP s_boxes, SEXP s_slot, SEXP s_blocked,
    SEXP s_bounds, SEXP s_px, SEXP s_py, SEXP s_tol) {
  int nb = LENGTH(s_boxes) / 9, np = LENGTH(s_px), ns = LENGTH(s_blocked);
  if (LENGTH(s_boxes) % 9 || LENGTH(s_slot) != nb ||
      LENGTH(s_py) != np || LENGTH(s_bounds) != (R_xlen_t)np * 4)
    error("c_arc_slots_body_hits(): inconsistent geometry inputs");
  const double *boxes = REAL(s_boxes), *bounds = REAL(s_bounds);
  const int *slot = INTEGER(s_slot);
  double tol = asReal(s_tol);
  SEXP answer = PROTECT(duplicate(s_blocked));
  int *blocked = LOGICAL(answer);
  for (int i = 0; i < nb; i++) {
    if ((i & 511) == 0) R_CheckUserInterrupt();
    if (slot[i] < 1 || slot[i] > ns) error("c_arc_slots_body_hits(): invalid slot");
    int k = slot[i] - 1;
    if (blocked[k]) continue;
    double xmin = boxes[i], xmax = boxes[i + nb];
    double ymin = boxes[i + 2 * nb], ymax = boxes[i + 3 * nb];
    for (int j = 0; j < np; j++) {
      if (!(xmax >= bounds[j] - tol && xmin <= bounds[j + np] + tol &&
          ymax >= bounds[j + 2 * np] - tol && ymin <= bounds[j + 3 * np] + tol)) continue;
      SEXP px = VECTOR_ELT(s_px, j), py = VECTOR_ELT(s_py, j);
      if (LENGTH(px) != LENGTH(py)) error("c_arc_slots_body_hits(): invalid polygon");
      if (c_box_feature_contact(LENGTH(px), REAL(px), REAL(py), tol, 1,
          xmin, xmax, ymin, ymax, boxes[i + 4 * nb], boxes[i + 5 * nb],
          boxes[i + 6 * nb], boxes[i + 7 * nb] * .5, boxes[i + 8 * nb] * .5)) {
        blocked[k] = 1;
        break;
      }
    }
  }
  UNPROTECT(1);
  return answer;
}

/* =========================================================================
 * 4. Ribbon Endpoint Gradient Mesh Rasterizer (ggchord_ribbon_mesh_fill)
 * ========================================================================= */

static inline int c_find_interval_left_open(double v, const double *arr, int n) {
  /* Number of elements strictly less than v (matches findInterval(v, arr, left.open = TRUE)) */
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = lo + ((hi - lo) >> 1);
    if (arr[mid] < v) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

static inline int c_find_interval_closed(double v, const double *arr, int n) {
  /* Number of elements <= v (matches findInterval(v, arr, left.open = FALSE)) */
  int lo = 0, hi = n;
  while (lo < hi) {
    int mid = lo + ((hi - lo) >> 1);
    if (arr[mid] <= v) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

static void c_raster_tri(double *values, int ny, int nx,
                         const double *xx, const double *yy,
                         double p1x, double p1y, double p2x, double p2y, double p3x, double p3y,
                         double v1, double v2, double v3) {
  double det = (p2y - p3y) * (p1x - p3x) + (p3x - p2x) * (p1y - p3y);
  if (fabs(det) < 1e-16) return;
  double inv_det = 1.0 / det;

  double xlo = p1x < p2x ? p1x : p2x; if (p3x < xlo) xlo = p3x;
  double xhi = p1x > p2x ? p1x : p2x; if (p3x > xhi) xhi = p3x;
  double ylo = p1y < p2y ? p1y : p2y; if (p3y < ylo) ylo = p3y;
  double yhi = p1y > p2y ? p1y : p2y; if (p3y > yhi) yhi = p3y;

  int ix0 = c_find_interval_left_open(xlo, xx, nx); /* 0-based first */
  int ix1 = c_find_interval_closed(xhi, xx, nx) - 1; /* 0-based last */
  int iy0 = c_find_interval_left_open(ylo, yy, ny);
  int iy1 = c_find_interval_closed(yhi, yy, ny) - 1;
  if (ix0 > ix1 || iy0 > iy1) return;

  double a1 = (p2y - p3y) * inv_det;
  double b1 = (p3x - p2x) * inv_det;
  double a2 = (p3y - p1y) * inv_det;
  double b2 = (p1x - p3x) * inv_det;

  for (int ix = ix0; ix <= ix1; ix++) {
    double dx = xx[ix] - p3x;
    double w1_x = a1 * dx;
    double w2_x = a2 * dx;
    double *col = values + (size_t)ix * (size_t)ny;
    for (int iy = iy0; iy <= iy1; iy++) {
      double dy = yy[iy] - p3y;
      double w1 = w1_x + b1 * dy;
      if (w1 < -1e-8) continue;
      double w2 = w2_x + b2 * dy;
      if (w2 < -1e-8) continue;
      double w3 = 1.0 - w1 - w2;
      if (w3 < -1e-8) continue;
      col[iy] = w1 * v1 + w2 * v2 + w3 * v3;
    }
  }
}

static int cmp_double_asc(const void *a, const void *b) {
  double da = *(const double *)a;
  double db = *(const double *)b;
  return (da > db) - (da < db);
}

/* Returns integer matrix (ny x nx) in R column-major order with 0 for masked-out pixels,
 * 1..256 for palette index of masked-in pixels (already flipped vertically ny:1 for rasterGrob!) */
SEXP c_ribbon_mesh_rasterize(SEXP s_ax, SEXP s_ay, SEXP s_bx, SEXP s_by, SEXP s_t,
                             SEXP s_px, SEXP s_py, SEXP s_xx, SEXP s_yy,
                             SEXP s_qx, SEXP s_qy, SEXP s_sx, SEXP s_sy) {
  int m = LENGTH(s_ax);
  int np = LENGTH(s_px);
  int nx = LENGTH(s_xx);
  int ny = LENGTH(s_yy);
  if (nx <= 0 || ny <= 0) return allocMatrix(INTSXP, ny > 0 ? ny : 0, nx > 0 ? nx : 0);
  if (m < 2 || np < 3) {
    SEXP empty = PROTECT(allocMatrix(INTSXP, ny, nx));
    memset(INTEGER(empty), 0, (size_t)nx * (size_t)ny * sizeof(int));
    UNPROTECT(1);
    return empty;
  }
  const double *ax = REAL(s_ax), *ay = REAL(s_ay);
  const double *bx = REAL(s_bx), *by = REAL(s_by);
  const double *tv = REAL(s_t);
  const double *px = REAL(s_px), *py = REAL(s_py);
  const double *xx = REAL(s_xx), *yy = REAL(s_yy);
  double qx = asReal(s_qx), qy = asReal(s_qy);
  double sx = asReal(s_sx), sy = asReal(s_sy);

  if ((double)nx * (double)ny > 64e6) {
    Rf_error("c_ribbon_mesh_rasterize(): raster grid exceeds 64M pixels");
  }
  size_t ntotal = (size_t)nx * (size_t)ny;
  double *values = (double *)R_alloc(ntotal, sizeof(double));

  /* 1. Initial endpoint cap values */
  for (int ix = 0; ix < nx; ix++) {
    double xv = xx[ix];
    double dxs = (xv - sx) * (xv - sx);
    double dxq = (xv - qx) * (xv - qx);
    double *col = values + (size_t)ix * (size_t)ny;
    for (int iy = 0; iy < ny; iy++) {
      double yv = yy[iy];
      double ds = dxs + (yv - sy) * (yv - sy);
      double dq = dxq + (yv - qy) * (yv - qy);
      col[iy] = (ds < dq) ? 1.0 : 0.0;
    }
  }

  /* 2. Rasterize quad triangles in exact original order */
  for (int i = 0; i < m - 1; i++) {
    if ((i & 31) == 0) R_CheckUserInterrupt();
    c_raster_tri(values, ny, nx, xx, yy,
                 ax[i], ay[i], ax[i + 1], ay[i + 1], bx[i + 1], by[i + 1],
                 tv[i], tv[i + 1], tv[i + 1]);
    c_raster_tri(values, ny, nx, xx, yy,
                 ax[i], ay[i], bx[i + 1], by[i + 1], bx[i], by[i],
                 tv[i], tv[i + 1], tv[i]);
  }

  /* 3. Scanline even-odd polygon mask + convert to 1..256 palette indices (flipped ny:1) */
  SEXP ans = PROTECT(allocMatrix(INTSXP, ny, nx));
  int *out = INTEGER(ans);
  memset(out, 0, ntotal * sizeof(int));

  double *cuts = (double *)R_alloc((size_t)(np > 0 ? np : 1), sizeof(double));
  for (int iy = 0; iy < ny; iy++) {
    if ((iy & 127) == 0) R_CheckUserInterrupt();
    double y = yy[iy];
    int nc = 0;
    for (int e = 0; e < np; e++) {
      int e2 = (e + 1 == np) ? 0 : (e + 1);
      double y1 = py[e], y2 = py[e2];
      if ((y1 > y) != (y2 > y)) {
        cuts[nc++] = px[e] + (y - y1) * (px[e2] - px[e]) / (y2 - y1);
      }
    }
    if (nc < 2) continue;
    if (nc > 2) qsort(cuts, (size_t)nc, sizeof(double), cmp_double_asc);
    else if (cuts[0] > cuts[1]) { double tmp = cuts[0]; cuts[0] = cuts[1]; cuts[1] = tmp; }

    int dst_row = ny - 1 - iy;
    int ci = 0;
    for (int ix = 0; ix < nx; ix++) {
      double xv = xx[ix];
      while (ci < nc && cuts[ci] <= xv) ci++;
      if (ci & 1) {
        double val = values[(size_t)ix * (size_t)ny + (size_t)iy];
        if (!R_FINITE(val)) continue;
        int idx = (int)floor(val * 255.0 + 0.5) + 1;
        if (idx < 1) idx = 1;
        if (idx > 256) idx = 256;
        out[(size_t)ix * (size_t)ny + (size_t)dst_row] = idx;
      }
    }
  }

  UNPROTECT(1);
  return ans;
}

/* =========================================================================
 * 5. Vectorized Perimeter Line-Hits-Box & Contour Contact
 * ========================================================================= */

SEXP c_perimeter_line_hits_box(SEXP s_x, SEXP s_y, SEXP s_dx, SEXP s_dy,
                               SEXP s_tx, SEXP s_ty, SEXP s_w, SEXP s_h) {
  int nx = LENGTH(s_x), ny = LENGTH(s_y), ndx = LENGTH(s_dx), ndy = LENGTH(s_dy);
  int ntx = LENGTH(s_tx), nty = LENGTH(s_ty), nw = LENGTH(s_w), nh = LENGTH(s_h);
  if (!nx || !ny || !ndx || !ndy || !ntx || !nty || !nw || !nh) return allocVector(LGLSXP, 0);
  int n = nx;
  if (ny > n) n = ny;
  if (ndx > n) n = ndx;
  if (ndy > n) n = ndy;
  if (ntx > n) n = ntx;
  if (nty > n) n = nty;
  if (nw > n) n = nw;
  if (nh > n) n = nh;
  const double *x = REAL(s_x), *y = REAL(s_y), *dx = REAL(s_dx), *dy = REAL(s_dy);
  const double *tx = REAL(s_tx), *ty = REAL(s_ty), *w = REAL(s_w), *h = REAL(s_h);
  SEXP ans = PROTECT(allocVector(LGLSXP, n));
  int *out = LOGICAL(ans);
  for (int i = 0; i < n; i++) {
    out[i] = c_perim_line_hits_box(
      x[nx == 1 ? 0 : (i % nx)],
      y[ny == 1 ? 0 : (i % ny)],
      dx[ndx == 1 ? 0 : (i % ndx)],
      dy[ndy == 1 ? 0 : (i % ndy)],
      tx[ntx == 1 ? 0 : (i % ntx)],
      ty[nty == 1 ? 0 : (i % nty)],
      w[nw == 1 ? 0 : (i % nw)],
      h[nh == 1 ? 0 : (i % nh)]
    );
  }
  UNPROTECT(1);
  return ans;
}

static inline void c_contour_envelope(ContourCand *a) {
  double xlo = a->bx < a->ex ? a->bx : a->ex; if (a->xmin < xlo) xlo = a->xmin;
  double xhi = a->bx > a->ex ? a->bx : a->ex; if (a->xmax > xhi) xhi = a->xmax;
  double ylo = a->by < a->ey ? a->by : a->ey; if (a->ymin < ylo) ylo = a->ymin;
  double yhi = a->by > a->ey ? a->by : a->ey; if (a->ymax > yhi) yhi = a->ymax;
  a->exmin = xlo; a->exmax = xhi; a->eymin = ylo; a->eymax = yhi;
}

SEXP c_contour_contact(SEXP s_abx, SEXP s_aby, SEXP s_aex, SEXP s_aey,
                       SEXP s_axmin, SEXP s_axmax, SEXP s_aymin, SEXP s_aymax,
                       SEXP s_bbx, SEXP s_bby, SEXP s_bex, SEXP s_bey,
                       SEXP s_bxmin, SEXP s_bxmax, SEXP s_bymin, SEXP s_bymax,
                       SEXP s_padding, SEXP s_clearance) {
  int na = LENGTH(s_abx), nb = LENGTH(s_bbx);
  if (na == 0 || nb == 0) return allocVector(INTSXP, 0);
  int n = na > nb ? na : nb;
  double padding = asReal(s_padding);
  double clearance = asReal(s_clearance);
  double env_pad = (padding > clearance ? padding : clearance) + 1e-6;
  const double *abx = REAL(s_abx), *aby = REAL(s_aby), *aex = REAL(s_aex), *aey = REAL(s_aey);
  const double *axmin = REAL(s_axmin), *axmax = REAL(s_axmax), *aymin = REAL(s_aymin), *aymax = REAL(s_aymax);
  const double *bbx = REAL(s_bbx), *bby = REAL(s_bby), *bex = REAL(s_bex), *bey = REAL(s_bey);
  const double *bxmin = REAL(s_bxmin), *bxmax = REAL(s_bxmax), *bymin = REAL(s_bymin), *bymax = REAL(s_bymax);

  SEXP ans = PROTECT(allocVector(INTSXP, n));
  int *out = INTEGER(ans);
  for (int i = 0; i < n; i++) {
    int ia = (na == 1) ? 0 : (i % na);
    int ib = (nb == 1) ? 0 : (i % nb);
    ContourCand a, b;
    a.bx = abx[ia]; a.by = aby[ia]; a.ex = aex[ia]; a.ey = aey[ia];
    a.xmin = axmin[ia]; a.xmax = axmax[ia]; a.ymin = aymin[ia]; a.ymax = aymax[ia];
    c_contour_envelope(&a);

    b.bx = bbx[ib]; b.by = bby[ib]; b.ex = bex[ib]; b.ey = bey[ib];
    b.xmin = bxmin[ib]; b.xmax = bxmax[ib]; b.ymin = bymin[ib]; b.ymax = bymax[ib];
    c_contour_envelope(&b);

    out[i] = c_contour_contact_one(&a, &b, padding, clearance, env_pad);
  }
  UNPROTECT(1);
  return ans;
}

/* Filter the existing ordered-row feasibility matrix without copying one
 * complete candidate row per pair. The contact predicate and margins are
 * identical to c_contour_contact(). */
SEXP c_contour_order_edges(SEXP s_a, SEXP s_b, SEXP s_possible,
    SEXP s_padding, SEXP s_clearance) {
  int na = LENGTH(s_a) / 8, nb = LENGTH(s_b) / 8;
  if (LENGTH(s_a) % 8 || LENGTH(s_b) % 8 ||
      XLENGTH(s_possible) != (R_xlen_t)na * nb)
    error("c_contour_order_edges(): inconsistent dimensions");
  double padding = asReal(s_padding), clearance = asReal(s_clearance);
  double env_pad = (padding > clearance ? padding : clearance) + 1e-6;
  ContourCand *a = (ContourCand *)R_alloc(na, sizeof(ContourCand));
  ContourCand *b = (ContourCand *)R_alloc(nb, sizeof(ContourCand));
  for (int side = 0; side < 2; side++) {
    const double *p = REAL(side ? s_b : s_a);
    int n = side ? nb : na;
    ContourCand *pool = side ? b : a;
    for (int i = 0; i < n; i++) {
      ContourCand *c = pool + i;
      c->bx = p[i]; c->by = p[i + n];
      c->ex = p[i + 2 * n]; c->ey = p[i + 3 * n];
      c->xmin = p[i + 4 * n]; c->xmax = p[i + 5 * n];
      c->ymin = p[i + 6 * n]; c->ymax = p[i + 7 * n];
      c_contour_envelope(c);
    }
  }
  SEXP ans = PROTECT(duplicate(s_possible));
  int *possible = LOGICAL(ans);
  for (int j = 0; j < nb; j++) {
    if ((j & 127) == 0) R_CheckUserInterrupt();
    for (int i = 0; i < na; i++) {
      R_xlen_t k = i + (R_xlen_t)j * na;
      if (possible[k] == 1 && c_contour_contact_one(a + i, b + j,
          padding, clearance, env_pad) > 0) possible[k] = 0;
    }
  }
  UNPROTECT(1);
  return ans;
}

/* =========================================================================
 * 5. Fast Circular Callout Beam Solver (zero R environments, R_alloc only)
 * ========================================================================= */

static inline int c_bounds_overlap_tol(const double *a, const double *b, double tol) {
  return (a[0] <= b[1] + tol) && (b[0] <= a[1] + tol) &&
         (a[2] <= b[3] + tol) && (b[2] <= a[3] + tol);
}

static inline int c_sat_box_overlap(const double *a, const double *b, double tol) {
  /* layout: [0]=xmin,[1]=xmax,[2]=ymin,[3]=ymax,[4]=cx,[5]=cy,[6]=ca,[7]=sa,[8]=hw,[9]=hh */
  if (!(a[0] < b[1] - tol && a[1] > b[0] + tol &&
        a[2] < b[3] - tol && a[3] > b[2] + tol)) return 0;
  double ca = a[6], sa = a[7], ac = ca * ca + sa * sa, aw = a[8], ah = a[9];
  double cb = b[6], sb = b[7], bc = cb * cb + sb * sb, bw = b[8], bh = b[9];
  double x = b[4] - a[4], y = b[5] - a[5];
  double par = fabs(ca * cb + sa * sb);
  double perp = fabs(sa * cb - ca * sb);
  return (fabs(x * ca + y * sa) < aw * ac + bw * par + bh * perp - tol) &&
         (fabs(-x * sa + y * ca) < ah * ac + bw * perp + bh * par - tol) &&
         (fabs(x * cb + y * sb) < aw * par + ah * perp + bw * bc - tol) &&
         (fabs(-x * sb + y * cb) < aw * perp + ah * par + bh * bc - tol);
}

/* Use the open-interior slab rule of the solver. Unlike a boolean
 * piercing test, the first entry coordinate must retain R's separate
 * multiplication and addition rounding. */
static inline int c_seg_glyph_interval(const double *seg, const double *g,
    double *start, double *end) {
  double x0 = seg[0], y0 = seg[1], x1 = seg[2], y1 = seg[3];
  double cx = g[0], cy = g[1], ca = g[2], sa = g[3], hw = g[4], hh = g[5];
  double rx = x0 - cx, ry = y0 - cy;
  double dx = x1 - x0, dy = y1 - y0;
  volatile double ox_a = rx * ca, ox_b = ry * sa;
  volatile double oy_a = -rx * sa, oy_b = ry * ca;
  volatile double vx_a = dx * ca, vx_b = dy * sa;
  volatile double vy_a = -dx * sa, vy_b = dy * ca;
  double ox = ox_a + ox_b, oy = oy_a + oy_b;
  double vx = vx_a + vx_b, vy = vy_a + vy_b;
  int px = fabs(vx) < 1e-10;
  int py = fabs(vy) < 1e-10;
  if ((px && fabs(ox) >= hw) || (py && fabs(oy) >= hh)) return 0;
  double tx0 = 0.0, tx1 = 1.0, ty0 = 0.0, ty1 = 1.0;
  if (!px) {
    double a = (-hw - ox) / vx, b = (hw - ox) / vx;
    tx0 = a < b ? a : b; tx1 = a > b ? a : b;
  }
  if (!py) {
    double a = (-hh - oy) / vy, b = (hh - oy) / vy;
    ty0 = a < b ? a : b; ty1 = a > b ? a : b;
  }
  double st = tx0 > ty0 ? tx0 : ty0; if (st < 0.0) st = 0.0;
  double en = tx1 < ty1 ? tx1 : ty1; if (en > 1.0) en = 1.0;
  *start = st;
  *end = en;
  return st < en - 1e-10;
}

static inline int c_seg_pierces_glyph(const double *seg, const double *g) {
  /* seg: [0]=x0,[1]=y0,[2]=x1,[3]=y1; g: [0]=cx,[1]=cy,[2]=ca,[3]=sa,[4]=hw,[5]=hh */
  double x0 = seg[0], y0 = seg[1], x1 = seg[2], y1 = seg[3];
  double cx = g[0], cy = g[1], ca = g[2], sa = g[3], hw = g[4], hh = g[5];
  double ex = fabs(ca) * hw + fabs(sa) * hh;
  double ey = fabs(sa) * hw + fabs(ca) * hh;
  double sminx = x0 < x1 ? x0 : x1, smaxx = x0 > x1 ? x0 : x1;
  double sminy = y0 < y1 ? y0 : y1, smaxy = y0 > y1 ? y0 : y1;
  if (cx - ex > smaxx + 1e-9 || cx + ex < sminx - 1e-9 ||
      cy - ey > smaxy + 1e-9 || cy + ey < sminy - 1e-9) return 0;
  double rx = x0 - cx, ry = y0 - cy;
  double dx = x1 - x0, dy = y1 - y0;
  double ox = rx * ca + ry * sa;
  double oy = -rx * sa + ry * ca;
  double vx = dx * ca + dy * sa;
  double vy = -dx * sa + dy * ca;
  int px = fabs(vx) < 1e-10;
  int py = fabs(vy) < 1e-10;
  if ((px && fabs(ox) >= hw) || (py && fabs(oy) >= hh)) return 0;
  double tx0 = 0.0, tx1 = 1.0, ty0 = 0.0, ty1 = 1.0;
  if (!px) {
    double a = (-hw - ox) / vx, b = (hw - ox) / vx;
    tx0 = a < b ? a : b; tx1 = a > b ? a : b;
  }
  if (!py) {
    double a = (-hh - oy) / vy, b = (hh - oy) / vy;
    ty0 = a < b ? a : b; ty1 = a > b ? a : b;
  }
  double st = tx0 > ty0 ? tx0 : ty0; if (st < 0.0) st = 0.0;
  double en = tx1 < ty1 ? tx1 : ty1; if (en > 1.0) en = 1.0;
  return (st < en - 1e-10) && (st < 1.0 - 1e-7) && (en > 1e-7);
}

/* Keep each product rounded separately, as in the vector R expressions
 * that define the physical leader coordinates. */
static inline double c_rounded_product(double a, double b) {
  volatile double value = a * b;
  return value;
}

static double c_first_painted_contact(const double *seg, int n,
    const double *cx, const double *cy, const double *ca, const double *sa,
    const double *hw, const double *hh, const int *painted) {
  double first = R_PosInf;
  for (int i = 0; i < n; i++) if (painted[i]) {
    double g[] = {cx[i], cy[i], ca[i], sa[i], hw[i], hh[i]};
    double st, en;
    if (c_seg_glyph_interval(seg, g, &st, &en) && st < first) first = st;
  }
  return first;
}

/* Normal stem and optional elbow of an interior callout. Return the two
 * or four end coordinates; an empty result uses the ordinary route fallback. */
static int c_inner_glyph_route_one(const double *attachment, const double *direction,
    double stem, int n, const double *cx, const double *cy, const double *ca,
    const double *sa, const double *hw, const double *hh, const int *painted, double *out) {
  double clearance = .25 / 25.4;
  double far = -1.0;
  for (int i = 0; i < n; i++) if (painted[i]) {
    for (int k = 0; k < 4; k++) {
      double along = k < 2 ? -hw[i] : hw[i];
      double across = (k == 0 || k == 3) ? -hh[i] : hh[i];
      double x = cx[i] + c_rounded_product(along, ca[i]) -
        c_rounded_product(across, sa[i]);
      double y = cy[i] + c_rounded_product(along, sa[i]) +
        c_rounded_product(across, ca[i]);
      double dx = x - attachment[0], dy = y - attachment[1];
      double d2 = c_rounded_product(dx, dx) + c_rounded_product(dy, dy);
      if (d2 > far) far = d2;
    }
  }
  if (far < 0) return 0;
  double reach = sqrt(far) + clearance;
  double ray[] = {attachment[0], attachment[1],
    attachment[0] + c_rounded_product(direction[0], reach),
    attachment[1] + c_rounded_product(direction[1], reach)};
  double first = c_first_painted_contact(ray, n, cx, cy, ca, sa, hw, hh, painted);
  if (R_FINITE(first)) {
    double distance = fmax(0, c_rounded_product(first, reach) - clearance);
    out[0] = attachment[0] + c_rounded_product(direction[0], distance);
    out[1] = attachment[1] + c_rounded_product(direction[1], distance);
    return 2;
  }
  if (stem <= clearance) return 0;
  double bend[] = {attachment[0] + c_rounded_product(direction[0], stem),
    attachment[1] + c_rounded_product(direction[1], stem)};
  int nearest = -1;
  double best = R_PosInf;
  for (int i = 0; i < n; i++) if (painted[i]) {
    double dx = cx[i] - bend[0], dy = cy[i] - bend[1];
    double d2 = c_rounded_product(dx, dx) + c_rounded_product(dy, dy);
    if (d2 < best) { best = d2; nearest = i; }
  }
  if (nearest < 0) return 0;
  double dx = cx[nearest] - bend[0], dy = cy[nearest] - bend[1];
  reach = sqrt(c_rounded_product(dx, dx) + c_rounded_product(dy, dy));
  double forward = c_rounded_product(dx, direction[0]) +
    c_rounded_product(dy, direction[1]);
  if (reach <= clearance || forward < -clearance) return 0;
  double leg[] = {bend[0], bend[1], bend[0] + dx, bend[1] + dy};
  first = c_first_painted_contact(leg, n, cx, cy, ca, sa, hw, hh, painted);
  if (!R_FINITE(first)) return 0;
  double fraction = fmax(0, first - clearance / reach);
  out[0] = bend[0];
  out[1] = bend[1];
  out[2] = bend[0] + c_rounded_product(dx, fraction);
  out[3] = bend[1] + c_rounded_product(dy, fraction);
  return 4;
}

SEXP c_inner_glyph_route(SEXP s_attachment, SEXP s_direction, SEXP s_stem,
    SEXP s_cx, SEXP s_cy, SEXP s_ca, SEXP s_sa, SEXP s_hw, SEXP s_hh,
    SEXP s_painted) {
  int n = LENGTH(s_cx);
  if (LENGTH(s_attachment) != 2 || LENGTH(s_direction) != 2 ||
      LENGTH(s_cy) != n || LENGTH(s_ca) != n || LENGTH(s_sa) != n ||
      LENGTH(s_hw) != n || LENGTH(s_hh) != n || LENGTH(s_painted) != n)
    error("c_inner_glyph_route(): inconsistent geometry inputs");
  const double *attachment = REAL(s_attachment), *direction = REAL(s_direction);
  const double *cx = REAL(s_cx), *cy = REAL(s_cy), *ca = REAL(s_ca), *sa = REAL(s_sa);
  const double *hw = REAL(s_hw), *hh = REAL(s_hh);
  const int *painted = LOGICAL(s_painted);
  double coords[4];
  int count = c_inner_glyph_route_one(attachment, direction, asReal(s_stem), n,
    cx, cy, ca, sa, hw, hh, painted, coords);
  SEXP ans = PROTECT(allocVector(REALSXP, count));
  for (int i = 0; i < count; i++) REAL(ans)[i] = coords[i];
  UNPROTECT(1);
  return ans;
}

/* All trial slots have the same measured glyph sequence. Generate their
 * normal-stem and elbow routes in that order from packed physical boxes. */
SEXP c_inner_glyph_routes(SEXP s_attachment, SEXP s_direction, SEXP s_stem,
    SEXP s_cx, SEXP s_cy, SEXP s_ca, SEXP s_sa, SEXP s_hw, SEXP s_hh,
    SEXP s_painted) {
  int n = LENGTH(s_stem), ng = LENGTH(s_painted);
  R_xlen_t total = (R_xlen_t)n * ng;
  if (XLENGTH(s_attachment) != (R_xlen_t)2 * n ||
      XLENGTH(s_direction) != (R_xlen_t)2 * n || XLENGTH(s_cx) != total ||
      XLENGTH(s_cy) != total || XLENGTH(s_ca) != total || XLENGTH(s_sa) != total ||
      XLENGTH(s_hw) != total || XLENGTH(s_hh) != total)
    error("c_inner_glyph_routes(): inconsistent geometry inputs");
  const double *attachment = REAL(s_attachment), *direction = REAL(s_direction);
  const double *stem = REAL(s_stem), *cx = REAL(s_cx), *cy = REAL(s_cy);
  const double *ca = REAL(s_ca), *sa = REAL(s_sa), *hw = REAL(s_hw), *hh = REAL(s_hh);
  const int *painted = LOGICAL(s_painted);
  SEXP ans = PROTECT(allocMatrix(REALSXP, 5, n));
  for (int i = 0; i < n; i++) {
    if ((i & 255) == 0) R_CheckUserInterrupt();
    R_xlen_t k = (R_xlen_t)i * ng;
    double *route = REAL(ans) + (R_xlen_t)i * 5;
    for (int j = 1; j < 5; j++) route[j] = NA_REAL;
    route[0] = c_inner_glyph_route_one(attachment + (R_xlen_t)i * 2,
      direction + (R_xlen_t)i * 2, stem[i], ng, cx + k, cy + k, ca + k,
      sa + k, hw + k, hh + k, painted, route + 1);
  }
  UNPROTECT(1);
  return ans;
}

/* The R leader-crossing rule requires opposing orientation products.
 * Its tolerance and exclusion of collinear overlap differ from contour
 * contact, so keep those two predicates distinct. */
static inline double c_orient_proper(double ax, double ay, double bx, double by,
    double cx, double cy) {
  return c_rounded_product(bx - ax, cy - ay) - c_rounded_product(by - ay, cx - ax);
}

/* Use precisely the existing contour two-leg predicates. Their strict
 * intersections and open-box clipping are distinct from the independent
 * callout contact policy used by the joint solver. */
static inline int c_contour_strict_cross(double ax, double ay, double bx, double by,
    double cx, double cy, double dx, double dy) {
  double o1 = c_orient_proper(ax, ay, bx, by, cx, cy);
  double o2 = c_orient_proper(ax, ay, bx, by, dx, dy);
  double o3 = c_orient_proper(cx, cy, dx, dy, ax, ay);
  double o4 = c_orient_proper(cx, cy, dx, dy, bx, by);
  return o1 * o2 < 0 && o3 * o4 < 0;
}

/* Columns are root, shoulder, endpoint and text centre x/y, then width
 * and height. Protect all ten coerced columns until the caller returns. */
static int c_contour_columns(SEXP geometry, const double *columns[10]) {
  if (TYPEOF(geometry) != VECSXP || LENGTH(geometry) != 10)
    error("inconsistent contour geometry fields");
  int n = LENGTH(VECTOR_ELT(geometry, 0));
  for (int k = 0; k < 10; k++) {
    SEXP column = VECTOR_ELT(geometry, k);
    if (LENGTH(column) != n) error("inconsistent contour coordinate lengths");
    columns[k] = REAL(PROTECT(coerceVector(column, REALSXP)));
  }
  return n;
}

static inline int c_contour_row_finite(const double *columns[10], int i) {
  for (int k = 0; k < 10; k++)
    if (!R_FINITE(columns[k][i])) return 0;
  return 1;
}

static inline int c_contour_legs_pair(const double *a[10], int i, const double *b[10], int j) {
  double ax = a[2][i], ay = a[3][i], bx = b[2][j], by = b[3][j];
  double rx = a[4][i] - ax, ry = a[5][i] - ay;
  double sx = b[4][j] - bx, sy = b[5][j] - by;
  double acx = a[6][i], acy = a[7][i], aw = a[8][i], ah = a[9][i];
  double bcx = b[6][j], bcy = b[7][j], bw = b[8][j], bh = b[9][j];
  if (fabs(acx - bcx) < (aw + bw) * .5 && fabs(acy - bcy) < (ah + bh) * .5) {
    return 1;
  }
  double den = c_rounded_product(rx, sy) - c_rounded_product(ry, sx);
  int cross = 0;
  if (R_FINITE(den) && fabs(den) > 1e-9) {
    double t = (c_rounded_product(bx - ax, sy) - c_rounded_product(by - ay, sx)) / den;
    double u = (c_rounded_product(bx - ax, ry) - c_rounded_product(by - ay, rx)) / den;
    cross = t > 1e-9 && t < 1 - 1e-9 && u > 1e-9 && u < 1 - 1e-9;
  }
  double arx = a[0][i], ary = a[1][i], brx = b[0][j], bry = b[1][j];
  return cross ||
    c_perim_line_hits_box(ax, ay, rx, ry, bcx, bcy, bw, bh) ||
    c_perim_line_hits_box(bx, by, sx, sy, acx, acy, aw, ah) ||
    c_contour_strict_cross(arx, ary, ax, ay, bx, by, b[4][j], b[5][j]) ||
    c_contour_strict_cross(brx, bry, bx, by, ax, ay, a[4][i], a[5][i]) ||
    c_perim_line_hits_box(arx, ary, ax - arx, ay - ary, bcx, bcy, bw, bh) ||
    c_perim_line_hits_box(brx, bry, bx - brx, by - bry, acx, acy, aw, ah);
}

SEXP c_contour_legs_blocked(SEXP s_a, SEXP s_b) {
  const double *a[10], *b[10];
  int na = c_contour_columns(s_a, a), nb = c_contour_columns(s_b, b);
  if (na && nb && na != nb && na != 1 && nb != 1)
    error("c_contour_legs_blocked(): inconsistent pair lengths");
  int n = na && nb ? (na > nb ? na : nb) : 0;
  SEXP ans = PROTECT(allocVector(LGLSXP, n));
  int *out = LOGICAL(ans);
  for (int k = 0; k < n; k++) {
    if ((k & 4095) == 0) R_CheckUserInterrupt();
    int i = na == 1 ? 0 : k, j = nb == 1 ? 0 : k;
    out[k] = c_contour_row_finite(a, i) && c_contour_row_finite(b, j) ?
      c_contour_legs_pair(a, i, b, j) : NA_LOGICAL;
  }
  UNPROTECT(21);
  return ans;
}

SEXP c_contour_fans_clear(SEXP s_geometry) {
  const double *a[10];
  int n = c_contour_columns(s_geometry, a);
  double *xmin = (double *)R_alloc((size_t)n, sizeof(double));
  double *xmax = (double *)R_alloc((size_t)n, sizeof(double));
  double *ymin = (double *)R_alloc((size_t)n, sizeof(double));
  double *ymax = (double *)R_alloc((size_t)n, sizeof(double));
  for (int i = 0; i < n; i++) {
    if (!c_contour_row_finite(a, i)) {
      UNPROTECT(10);
      return ScalarLogical(NA_LOGICAL);
    }
    xmin[i] = fmin(fmin(a[0][i], a[2][i]), a[6][i] - a[8][i] * .5);
    xmax[i] = fmax(fmax(a[0][i], a[2][i]), a[6][i] + a[8][i] * .5);
    ymin[i] = fmin(fmin(a[1][i], a[3][i]), a[7][i] - a[9][i] * .5);
    ymax[i] = fmax(fmax(a[1][i], a[3][i]), a[7][i] + a[9][i] * .5);
  }
  for (int i = 0; i < n; i++) {
    if ((i & 255) == 0) R_CheckUserInterrupt();
    for (int j = 0; j < i; j++) {
      if (xmin[i] < xmax[j] && xmax[i] > xmin[j] &&
          ymin[i] < ymax[j] && ymax[i] > ymin[j] &&
          c_contour_legs_pair(a, i, a, j)) {
        UNPROTECT(10);
        return ScalarLogical(FALSE);
      }
    }
  }
  UNPROTECT(10);
  return ScalarLogical(TRUE);
}

SEXP c_inner_leaders_cross(SEXP s_a0x, SEXP s_a0y, SEXP s_a1x, SEXP s_a1y,
    SEXP s_b0x, SEXP s_b0y, SEXP s_b1x, SEXP s_b1y) {
  int na = LENGTH(s_a0x), nb = LENGTH(s_b0x);
  if (LENGTH(s_a0y) != na || LENGTH(s_a1x) != na || LENGTH(s_a1y) != na ||
      LENGTH(s_b0y) != nb || LENGTH(s_b1x) != nb || LENGTH(s_b1y) != nb)
    error("c_inner_leaders_cross(): inconsistent route inputs");
  const double *ax = REAL(s_a0x), *ay = REAL(s_a0y), *bx = REAL(s_a1x), *by = REAL(s_a1y);
  const double *cx = REAL(s_b0x), *cy = REAL(s_b0y), *dx = REAL(s_b1x), *dy = REAL(s_b1y);
  for (int i = 0; i < na; i++) {
    if (!R_FINITE(ax[i]) || !R_FINITE(ay[i]) || !R_FINITE(bx[i]) || !R_FINITE(by[i]))
      return ScalarLogical(NA_LOGICAL);
    for (int j = 0; j < nb; j++) {
      if (!R_FINITE(cx[j]) || !R_FINITE(cy[j]) || !R_FINITE(dx[j]) || !R_FINITE(dy[j]))
        return ScalarLogical(NA_LOGICAL);
      if (fmax(ax[i], bx[i]) < fmin(cx[j], dx[j]) ||
          fmax(cx[j], dx[j]) < fmin(ax[i], bx[i]) ||
          fmax(ay[i], by[i]) < fmin(cy[j], dy[j]) ||
          fmax(cy[j], dy[j]) < fmin(ay[i], by[i])) continue;
      double o1 = c_orient_proper(ax[i], ay[i], bx[i], by[i], cx[j], cy[j]);
      double o2 = c_orient_proper(ax[i], ay[i], bx[i], by[i], dx[j], dy[j]);
      if (!(o1 * o2 < -1e-10)) continue;
      double o3 = c_orient_proper(cx[j], cy[j], dx[j], dy[j], ax[i], ay[i]);
      double o4 = c_orient_proper(cx[j], cy[j], dx[j], dy[j], bx[i], by[i]);
      if (o3 * o4 < -1e-10) return ScalarLogical(TRUE);
    }
  }
  return ScalarLogical(FALSE);
}

/* Test whole route and glyph pools without creating temporary R pair
 * tables. Bounds and trig values are the same measured arrays used by R. */
SEXP c_inner_leader_hits(SEXP s_x0, SEXP s_y0, SEXP s_x1, SEXP s_y1,
    SEXP s_cx, SEXP s_cy, SEXP s_geom, SEXP s_bounds) {
  int nr = LENGTH(s_x0), ng = LENGTH(s_cx);
  if (LENGTH(s_y0) != nr || LENGTH(s_x1) != nr || LENGTH(s_y1) != nr ||
      LENGTH(s_cy) != ng || LENGTH(s_geom) != 9 || LENGTH(s_bounds) != 4)
    error("c_inner_leader_hits(): inconsistent geometry inputs");
  for (int i = 0; i < 9; i++)
    if (LENGTH(VECTOR_ELT(s_geom, i)) != ng)
      error("c_inner_leader_hits(): inconsistent glyph geometry lengths");
  for (int i = 0; i < 4; i++)
    if (LENGTH(VECTOR_ELT(s_bounds, i)) != nr)
      error("c_inner_leader_hits(): inconsistent route bounds lengths");
  const double *x0 = REAL(s_x0), *y0 = REAL(s_y0), *x1 = REAL(s_x1), *y1 = REAL(s_y1);
  const double *cx = REAL(s_cx), *cy = REAL(s_cy);
  const double *ca = REAL(VECTOR_ELT(s_geom, 0)), *sa = REAL(VECTOR_ELT(s_geom, 1));
  const double *hw = REAL(VECTOR_ELT(s_geom, 2)), *hh = REAL(VECTOR_ELT(s_geom, 3));
  const double *bx0 = REAL(VECTOR_ELT(s_geom, 4)), *bx1 = REAL(VECTOR_ELT(s_geom, 5));
  const double *by0 = REAL(VECTOR_ELT(s_geom, 6)), *by1 = REAL(VECTOR_ELT(s_geom, 7));
  const int *valid = LOGICAL(VECTOR_ELT(s_geom, 8));
  const double *xmin = REAL(VECTOR_ELT(s_bounds, 0)), *xmax = REAL(VECTOR_ELT(s_bounds, 1));
  const double *ymin = REAL(VECTOR_ELT(s_bounds, 2)), *ymax = REAL(VECTOR_ELT(s_bounds, 3));
  for (int i = 0; i < nr; i++) {
    if (!R_FINITE(x0[i]) || !R_FINITE(y0[i]) || !R_FINITE(x1[i]) || !R_FINITE(y1[i]))
      return ScalarLogical(NA_LOGICAL);
    double seg[] = {x0[i], y0[i], x1[i], y1[i]};
    for (int j = 0; j < ng; j++) {
      if (!valid[j] || bx0[j] > xmax[i] + 1e-9 || bx1[j] < xmin[i] - 1e-9 ||
          by0[j] > ymax[i] + 1e-9 || by1[j] < ymin[i] - 1e-9) continue;
      double g[] = {cx[j], cy[j], ca[j], sa[j], hw[j], hh[j]};
      double st, en;
      if (c_seg_glyph_interval(seg, g, &st, &en) && st < 1 - 1e-7 && en > 1e-7)
        return ScalarLogical(TRUE);
    }
  }
  return ScalarLogical(FALSE);
}

/* Certify only words whose complete glyph envelopes are separated from
 * every fixed or occupied bounding rectangle. Uncertain cases retain the
 * normal exact polygon, glyph and leader checks. */
SEXP c_arc_clear_bounds(SEXP s_boxes, SEXP s_obstacles, SEXP s_glyph_count) {
  int glyphs = asInteger(s_glyph_count);
  int nb = LENGTH(s_boxes) / 4, no = LENGTH(s_obstacles) / 4;
  if (glyphs <= 0 || LENGTH(s_boxes) % 4 || LENGTH(s_obstacles) % 4 || nb % glyphs)
    error("c_arc_clear_bounds(): inconsistent geometry inputs");
  int n = nb / glyphs;
  const double *boxes = REAL(s_boxes), *obs = REAL(s_obstacles);
  SEXP ans = PROTECT(allocVector(LGLSXP, n));
  int *clear = LOGICAL(ans);
  for (int i = 0; i < n; i++) {
    if ((i & 255) == 0) R_CheckUserInterrupt();
    int start = i * glyphs, end = start + glyphs;
    double word[] = {R_PosInf, R_NegInf, R_PosInf, R_NegInf};
    clear[i] = 1;
    for (int k = start; k < end; k++) {
      word[0] = fmin(word[0], boxes[k]);
      word[1] = fmax(word[1], boxes[k + nb]);
      word[2] = fmin(word[2], boxes[k + 2 * nb]);
      word[3] = fmax(word[3], boxes[k + 3 * nb]);
    }
    for (int j = 0; j < no && clear[i]; j++) {
      double obstacle[] = {obs[j], obs[j + no], obs[j + 2 * no], obs[j + 3 * no]};
      if (!c_bounds_overlap_tol(word, obstacle, 1e-7)) continue;
      for (int k = start; k < end; k++) {
        double box[] = {boxes[k], boxes[k + nb], boxes[k + 2 * nb], boxes[k + 3 * nb]};
        if (c_bounds_overlap_tol(box, obstacle, 1e-7)) { clear[i] = 0; break; }
      }
    }
  }
  UNPROTECT(1);
  return ans;
}


typedef struct {
  int n;
  const int *opt_start;
  const int *opt_count;
  const double *angles;
  const double *opt_cost;
  const int *opt_track;
  const double *opt_angle;
  const double *box_bounds; /* 4 * total_opts */
  const double *line_bounds;/* 4 * total_opts */
  const int *box_start, *box_count;
  const double *boxes;      /* 10 * total_boxes */
  const int *ink_start, *ink_count;
  const double *inks;       /* 6 * total_inks */
  const int *line_start, *line_count;
  const double *lines;      /* 4 * total_lines */
  int ordered;
  double crossing_cost;
} CalloutCtx;

static double c_callout_pair(const CalloutCtx *ctx, int i, int j, int a, int b) {
  if (i > j) return c_callout_pair(ctx, j, i, b, a);
  int oi = ctx->opt_start[i] + a;
  int oj = ctx->opt_start[j] + b;
  int reverse = (ctx->opt_track[oi] > 0 && ctx->opt_track[oi] == ctx->opt_track[oj] &&
                 ctx->angles[i] + ctx->opt_angle[oi] > ctx->angles[j] + ctx->opt_angle[oj]);
  if (ctx->ordered && reverse) return R_PosInf;

  const double *bb_i = ctx->box_bounds + (ptrdiff_t)oi * 4;
  const double *bb_j = ctx->box_bounds + (ptrdiff_t)oj * 4;
  if (c_bounds_overlap_tol(bb_i, bb_j, 1e-9)) {
    int bs_i = ctx->box_start[oi], bc_i = ctx->box_count[oi];
    int bs_j = ctx->box_start[oj], bc_j = ctx->box_count[oj];
    for (int p = 0; p < bc_i; p++) {
      const double *bp = ctx->boxes + (ptrdiff_t)(bs_i + p) * 10;
      for (int q = 0; q < bc_j; q++) {
        const double *bq = ctx->boxes + (ptrdiff_t)(bs_j + q) * 10;
        if (c_sat_box_overlap(bp, bq, 1e-7)) return R_PosInf;
      }
    }
  }

  const double *lb_i = ctx->line_bounds + (ptrdiff_t)oi * 4;
  const double *lb_j = ctx->line_bounds + (ptrdiff_t)oj * 4;
  int ls_i = ctx->line_start[oi], lc_i = ctx->line_count[oi];
  int ls_j = ctx->line_start[oj], lc_j = ctx->line_count[oj];
  if (lc_i > 0 && lc_j > 0 && c_bounds_overlap_tol(lb_i, lb_j, 1e-9)) {
    for (int p = 0; p < lc_i; p++) {
      const double *sp = ctx->lines + (ptrdiff_t)(ls_i + p) * 4;
      for (int q = 0; q < lc_j; q++) {
        const double *sq = ctx->lines + (ptrdiff_t)(ls_j + q) * 4;
        if (c_seg_cross(sp[0], sp[1], sp[2], sp[3], sq[0], sq[1], sq[2], sq[3], 1e-10))
          return R_PosInf;
      }
    }
  }

  int p1 = 0;
  if (lc_i > 0 && c_bounds_overlap_tol(lb_i, bb_j, 1e-9)) {
    int is_j = ctx->ink_start[oj], ic_j = ctx->ink_count[oj];
    for (int p = 0; p < lc_i && !p1; p++) {
      const double *sp = ctx->lines + (ptrdiff_t)(ls_i + p) * 4;
      for (int q = 0; q < ic_j; q++) {
        if (c_seg_pierces_glyph(sp, ctx->inks + (ptrdiff_t)(is_j + q) * 6)) { p1 = 1; break; }
      }
    }
  }
  int p2 = 0;
  if (lc_j > 0 && c_bounds_overlap_tol(lb_j, bb_i, 1e-9)) {
    int is_i = ctx->ink_start[oi], ic_i = ctx->ink_count[oi];
    for (int p = 0; p < lc_j && !p2; p++) {
      const double *sp = ctx->lines + (ptrdiff_t)(ls_j + p) * 4;
      for (int q = 0; q < ic_i; q++) {
        if (c_seg_pierces_glyph(sp, ctx->inks + (ptrdiff_t)(is_i + q) * 6)) { p2 = 1; break; }
      }
    }
  }
  return ctx->crossing_cost * (double)(p1 + p2) + (reverse ? 3.0 : 0.0);
}

static double c_callout_track_cost(const int *sel, int n, int skip1, int skip2,
                                   const int *opt_start, const int *opt_track,
                                   int *used_buf, int *n_used_out) {
  int nu = 0;
  for (int i = 0; i < n; i++) {
    if (i == skip1 || i == skip2 || sel[i] < 0) continue;
    int t = opt_track[opt_start[i] + sel[i]];
    if (t <= 0) continue;
    int found = 0;
    for (int k = 0; k < nu; k++) if (used_buf[k] == t) { found = 1; break; }
    if (!found) used_buf[nu++] = t;
  }
  if (n_used_out) *n_used_out = nu;
  return 3.0 * (double)(nu > 2 ? nu - 2 : 0);
}

static inline double c_callout_with_track(const int *used_buf, int nu, int track) {
  int extra = 0;
  if (track > 0) {
    int found = 0;
    for (int k = 0; k < nu; k++) if (used_buf[k] == track) { found = 1; break; }
    if (!found) extra = 1;
  }
  int total = nu + extra;
  return 3.0 * (double)(total > 2 ? total - 2 : 0);
}

static int c_cmp_opt_order(const void *pa, const void *pb, void *vcosts) {
  int ia = *(const int *)pa, ib = *(const int *)pb;
  const double *c = (const double *)vcosts;
  if (c[ia] < c[ib]) return -1;
  if (c[ia] > c[ib]) return 1;
  return ia - ib;
}

static void c_sort_indices_by_cost(int *idx, int m, const double *costs) {
  /* Simple stable insertion sort (fast for small m, portable C11 without qsort_r differences) */
  for (int i = 1; i < m; i++) {
    int key = idx[i];
    double kc = costs[key];
    int j = i - 1;
    while (j >= 0 && (costs[idx[j]] > kc || (costs[idx[j]] == kc && idx[j] > key))) {
      idx[j + 1] = idx[j];
      j--;
    }
    idx[j + 1] = key;
  }
}

static void c_validate_packed_ranges(SEXP starts, SEXP counts, int n, R_xlen_t pool,
    const char *what, int allow_empty) {
  if (LENGTH(starts) != n || LENGTH(counts) != n)
    error("c_choose_callout_beam(): inconsistent %s range lengths", what);
  const int *start = INTEGER(starts), *count = INTEGER(counts);
  for (int i = 0; i < n; i++) {
    if (start[i] < 0 || count[i] < (allow_empty ? 0 : 1) ||
        (R_xlen_t)start[i] > pool || (R_xlen_t)count[i] > pool - start[i])
      error("c_choose_callout_beam(): invalid %s range", what);
  }
}

SEXP c_choose_callout_beam(SEXP s_opt_start, SEXP s_opt_count, SEXP s_angles,
                           SEXP s_opt_cost, SEXP s_opt_track, SEXP s_opt_angle,
                           SEXP s_box_bounds, SEXP s_line_bounds,
                           SEXP s_box_start, SEXP s_box_count, SEXP s_boxes,
                           SEXP s_ink_start, SEXP s_ink_count, SEXP s_inks,
                           SEXP s_line_start, SEXP s_line_count, SEXP s_lines,
                           SEXP s_beam_width, SEXP s_ordered, SEXP s_crossing_cost) {
  (void)c_cmp_opt_order;
  int n = LENGTH(s_opt_start);
  SEXP ans = PROTECT(allocVector(INTSXP, n));
  int *out = INTEGER(ans);
  if (n <= 0) { UNPROTECT(1); return ans; }

  int options = LENGTH(s_opt_cost);
  if (LENGTH(s_angles) != n || LENGTH(s_opt_track) != options ||
      LENGTH(s_opt_angle) != options || XLENGTH(s_box_bounds) != (R_xlen_t)4 * options ||
      XLENGTH(s_line_bounds) != (R_xlen_t)4 * options ||
      XLENGTH(s_boxes) % 10 || XLENGTH(s_inks) % 6 || XLENGTH(s_lines) % 4)
    error("c_choose_callout_beam(): inconsistent packed geometry lengths");
  c_validate_packed_ranges(s_opt_start, s_opt_count, n, options, "option", 0);
  c_validate_packed_ranges(s_box_start, s_box_count, options, XLENGTH(s_boxes) / 10, "box", 1);
  c_validate_packed_ranges(s_ink_start, s_ink_count, options, XLENGTH(s_inks) / 6, "ink", 1);
  c_validate_packed_ranges(s_line_start, s_line_count, options, XLENGTH(s_lines) / 4, "line", 1);

  CalloutCtx ctx;
  ctx.n = n;
  ctx.opt_start = INTEGER(s_opt_start);
  ctx.opt_count = INTEGER(s_opt_count);
  ctx.angles = REAL(s_angles);
  ctx.opt_cost = REAL(s_opt_cost);
  ctx.opt_track = INTEGER(s_opt_track);
  ctx.opt_angle = REAL(s_opt_angle);
  ctx.box_bounds = REAL(s_box_bounds);
  ctx.line_bounds = REAL(s_line_bounds);
  ctx.box_start = INTEGER(s_box_start);
  ctx.box_count = INTEGER(s_box_count);
  ctx.boxes = REAL(s_boxes);
  ctx.ink_start = INTEGER(s_ink_start);
  ctx.ink_count = INTEGER(s_ink_count);
  ctx.inks = REAL(s_inks);
  ctx.line_start = INTEGER(s_line_start);
  ctx.line_count = INTEGER(s_line_count);
  ctx.lines = REAL(s_lines);
  ctx.ordered = asLogical(s_ordered) == TRUE;
  ctx.crossing_cost = asReal(s_crossing_cost);

  int beam_width = asInteger(s_beam_width);
  if (beam_width < 0) beam_width = 0;

  const void *vmax = vmaxget();
  int *selected = (int *)R_alloc((size_t)n, sizeof(int));
  int *used_buf = (int *)R_alloc((size_t)(n > 0 ? n : 1), sizeof(int));
  for (int i = 0; i < n; i++) selected[i] = 0;

  /* Exact 2-word branch */
  if (n == 2 && ctx.crossing_cost >= 0.0 && beam_width > 0) {
    int m0 = ctx.opt_count[0], m1 = ctx.opt_count[1];
    int *ord0 = (int *)R_alloc((size_t)(m0 > 0 ? m0 : 1), sizeof(int));
    int *ord1 = (int *)R_alloc((size_t)(m1 > 0 ? m1 : 1), sizeof(int));
    for (int a = 0; a < m0; a++) ord0[a] = a;
    for (int b = 0; b < m1; b++) ord1[b] = b;
    const double *c0 = ctx.opt_cost + ctx.opt_start[0];
    const double *c1 = ctx.opt_cost + ctx.opt_start[1];
    c_sort_indices_by_cost(ord0, m0, c0);
    c_sort_indices_by_cost(ord1, m1, c1);
    int best0 = 0, best1 = 0;
    double best_score = c0[0] + c1[0] + c_callout_pair(&ctx, 0, 1, 0, 0);
    for (int ia = 0; ia < m0; ia++) {
      int a = ord0[ia];
      if (m1 == 0 || c0[a] + c1[ord1[0]] + 0.25 >= best_score) break;
      int row_best = -1;
      double row_score = R_PosInf;
      for (int ib = 0; ib < m1; ib++) {
        int b = ord1[ib];
        if (c0[a] + c1[b] + 0.25 >= best_score) break;
        double sc = c0[a] + c1[b] + c_callout_pair(&ctx, 0, 1, a, b);
        if (sc < row_score) {
          row_best = b;
          row_score = sc;
        }
      }
      /* Apply the improvement tolerance to the best candidate in the row. */
      if (row_best >= 0 && row_score + 0.25 < best_score) {
        best0 = a; best1 = row_best; best_score = row_score;
      }
    }
    out[0] = best0 + 1;
    out[1] = best1 + 1;
    vmaxset(vmax);
    UNPROTECT(1);
    return ans;
  }

  /* Beam search */
  int max_m = 1;
  for (int i = 0; i < n; i++) if (ctx.opt_count[i] > max_m) max_m = ctx.opt_count[i];

  int beam_cap = beam_width > 0 ? beam_width : 1;
  int *beam = (int *)R_alloc((size_t)beam_cap * (size_t)n, sizeof(int));
  double *beam_cost = (double *)R_alloc((size_t)beam_cap, sizeof(double));
  int *next_beam = (int *)R_alloc((size_t)beam_cap * (size_t)n, sizeof(int));
  double *next_cost = (double *)R_alloc((size_t)beam_cap, sizeof(double));
  int *ord_opt = (int *)R_alloc((size_t)max_m, sizeof(int));
  int *cand_a = (int *)R_alloc((size_t)max_m, sizeof(int));
  double *cand_v = (double *)R_alloc((size_t)max_m, sizeof(double));

  int n_beam = 1;
  for (int i = 0; i < n; i++) beam[i] = -1;
  beam_cost[0] = 0.0;

  if (beam_width > 0) {
    for (int i = 0; i < n; i++) {
      R_CheckUserInterrupt();
      int mi = ctx.opt_count[i];
      const double *ci = ctx.opt_cost + ctx.opt_start[i];
      for (int a = 0; a < mi; a++) ord_opt[a] = a;
      c_sort_indices_by_cost(ord_opt, mi, ci);

      int n_next = 0;
      double cutoff = R_PosInf;
      for (int st = 0; st < n_beam; st++) {
        int *bstate = beam + (ptrdiff_t)st * n;
        int nu = 0;
        double prior_tc = c_callout_track_cost(bstate, n, -1, -1, ctx.opt_start, ctx.opt_track, used_buf, &nu);
        double base = beam_cost[st];
        int na = 0;
        for (int ia = 0; ia < mi; ia++) {
          int a = ord_opt[ia];
          if (!R_FINITE(ci[a])) continue;
          if (ctx.crossing_cost >= 0.0 && R_FINITE(cutoff) && base + ci[a] >= cutoff) continue;
          cand_a[na] = a;
          cand_v[na] = ci[a];
          na++;
        }
        for (int j = 0; j < i && na > 0; j++) {
          int bj = bstate[j];
          int nw = 0;
          for (int k = 0; k < na; k++) {
            double v = cand_v[k] + c_callout_pair(&ctx, j, i, bj, cand_a[k]);
            if (!R_FINITE(v)) continue;
            if (ctx.crossing_cost >= 0.0 && R_FINITE(cutoff) && base + v >= cutoff) continue;
            cand_a[nw] = cand_a[k];
            cand_v[nw] = v;
            nw++;
          }
          na = nw;
        }
        for (int k = 0; k < na; k++) {
          int a = cand_a[k];
          double total = base + cand_v[k] +
            c_callout_with_track(used_buf, nu, ctx.opt_track[ctx.opt_start[i] + a]) - prior_tc;
          if (R_FINITE(cutoff) && total >= cutoff) continue;
          /* Insert into next_beam keeping sorted order up to beam_width */
          int pos = n_next;
          if (n_next < beam_width) {
            n_next++;
          } else {
            pos = beam_width - 1;
          }
          while (pos > 0 && next_cost[pos - 1] > total) {
            next_cost[pos] = next_cost[pos - 1];
            memcpy(next_beam + (ptrdiff_t)pos * n,
                   next_beam + (ptrdiff_t)(pos - 1) * n, (size_t)n * sizeof(int));
            pos--;
          }
          next_cost[pos] = total;
          int *dst = next_beam + (ptrdiff_t)pos * n;
          memcpy(dst, bstate, (size_t)n * sizeof(int));
          dst[i] = a;
          if (n_next == beam_width) cutoff = next_cost[beam_width - 1];
        }
      }
      if (n_next == 0) { n_beam = 0; break; }
      n_beam = n_next;
      memcpy(beam_cost, next_cost, (size_t)n_beam * sizeof(double));
      memcpy(beam, next_beam, (size_t)n_beam * (size_t)n * sizeof(int));
    }
  }

  /* Coordinate descent: forward then backward */
  double *marg = (double *)R_alloc((size_t)max_m, sizeof(double));
  for (int pass = 0; pass < 2 * n; pass++) {
    int i = pass < n ? pass : (2 * n - 1 - pass);
    int mi = ctx.opt_count[i];
    if (mi <= 0) continue;
    const double *ci = ctx.opt_cost + ctx.opt_start[i];
    int nu = 0;
    c_callout_track_cost(selected, n, i, -1, ctx.opt_start, ctx.opt_track, used_buf, &nu);
    if (ctx.crossing_cost >= 0.0) {
      double cur = ci[selected[i]];
      for (int j = 0; j < n && R_FINITE(cur); j++) {
        if (j == i) continue;
        cur += c_callout_pair(&ctx, j, i, selected[j], selected[i]);
      }
      cur += c_callout_with_track(used_buf, nu, ctx.opt_track[ctx.opt_start[i] + selected[i]]);
      double lb = R_PosInf;
      for (int a = 0; a < mi; a++) {
        double v = ci[a] + c_callout_with_track(used_buf, nu, ctx.opt_track[ctx.opt_start[i] + a]);
        if (v < lb) lb = v;
      }
      if (R_FINITE(cur) && cur <= lb + 0.25) continue;
    }
    int best_a = 0;
    double best_sc = R_PosInf;
    for (int a = 0; a < mi; a++) {
      double v = ci[a];
      for (int j = 0; j < n && R_FINITE(v); j++) {
        if (j == i) continue;
        v += c_callout_pair(&ctx, j, i, selected[j], a);
      }
      v += c_callout_with_track(used_buf, nu, ctx.opt_track[ctx.opt_start[i] + a]);
      marg[a] = v;
      if (a == 0 || v < best_sc) { best_sc = v; best_a = a; }
    }
    if (best_sc + 0.25 < marg[selected[i]]) selected[i] = best_a;
  }

  /* Adjacent pair swaps */
  double *left_m = (double *)R_alloc((size_t)max_m, sizeof(double));
  double *right_m = (double *)R_alloc((size_t)max_m, sizeof(double));
  int *used2 = (int *)R_alloc((size_t)(n > 0 ? n : 1), sizeof(int));
  for (int i = 0; i < n - 1; i++) {
    int j = i + 1;
    double cur_pair = c_callout_pair(&ctx, i, j, selected[i], selected[j]);
    if (cur_pair < 6.0) continue;
    int mi = ctx.opt_count[i], mj = ctx.opt_count[j];
    const double *ci = ctx.opt_cost + ctx.opt_start[i];
    const double *cj = ctx.opt_cost + ctx.opt_start[j];
    double min_r = R_PosInf;
    for (int a = 0; a < mi; a++) {
      double v = ci[a];
      for (int k = 0; k < n && R_FINITE(v); k++) {
        if (k == i || k == j) continue;
        v += c_callout_pair(&ctx, k, i, selected[k], a);
      }
      left_m[a] = v;
    }
    for (int b = 0; b < mj; b++) {
      double v = cj[b];
      for (int k = 0; k < n && R_FINITE(v); k++) {
        if (k == i || k == j) continue;
        v += c_callout_pair(&ctx, k, j, selected[k], b);
      }
      right_m[b] = v;
      if (v < min_r) min_r = v;
    }
    int nu = 0;
    double tc_all = c_callout_track_cost(selected, n, -1, -1, ctx.opt_start, ctx.opt_track, used_buf, &nu);
    double best_score = left_m[selected[i]] + right_m[selected[j]] + cur_pair + tc_all;
    int best_a = selected[i], best_b = selected[j];
    int nu_fixed = 0;
    c_callout_track_cost(selected, n, i, j, ctx.opt_start, ctx.opt_track, used_buf, &nu_fixed);
    for (int a = 0; a < mi; a++) {
      if (!R_FINITE(left_m[a]) || left_m[a] + min_r >= best_score) continue;
      int nu2 = nu_fixed;
      for (int u = 0; u < nu_fixed; u++) used2[u] = used_buf[u];
      int ta = ctx.opt_track[ctx.opt_start[i] + a];
      if (ta > 0) {
        int found = 0;
        for (int u = 0; u < nu2; u++) if (used2[u] == ta) { found = 1; break; }
        if (!found) used2[nu2++] = ta;
      }
      for (int b = 0; b < mj; b++) {
        if (!R_FINITE(right_m[b]) || left_m[a] + right_m[b] >= best_score) continue;
        double sc = left_m[a] + right_m[b] + c_callout_pair(&ctx, i, j, a, b) +
          c_callout_with_track(used2, nu2, ctx.opt_track[ctx.opt_start[j] + b]);
        if (sc + 0.25 < best_score) {
          best_score = sc; best_a = a; best_b = b;
        }
      }
    }
    selected[i] = best_a;
    selected[j] = best_b;
  }

  /* Final comparison against best beam assignment */
  if (beam_width > 0 && n_beam > 0) {
    double total = c_callout_track_cost(selected, n, -1, -1, ctx.opt_start, ctx.opt_track, used_buf, NULL);
    for (int i = 0; i < n; i++) total += ctx.opt_cost[ctx.opt_start[i] + selected[i]];
    for (int i = 0; i < n - 1 && R_FINITE(total); i++) {
      for (int j = i + 1; j < n && R_FINITE(total); j++) {
        total += c_callout_pair(&ctx, i, j, selected[i], selected[j]);
      }
    }
    if (beam_cost[0] + 0.25 < total) {
      memcpy(selected, beam, (size_t)n * sizeof(int));
    }
  }

  for (int i = 0; i < n; i++) out[i] = selected[i] + 1;
  vmaxset(vmax);
  UNPROTECT(1);
  return ans;
}
