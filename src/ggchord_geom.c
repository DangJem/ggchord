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
  int tried;
  int *picks;              /* output local indices in 0..open_len[j]-1 */
} CspCtx;

static inline int csp_compatible(CspCtx *csp, int a, int ia, int b, int ib) {
  int swapped = 0;
  if (a > b) {
    int t = a; a = b; b = t;
    t = ia; ia = ib; ib = t;
    swapped = 1;
  }
  (void)swapped;
  int pair_idx = a * csp->gsize + b;
  int na = csp->open_len[a];
  int nb = csp->open_len[b];
  unsigned char *mat = csp->pair_mat[pair_idx];
  if (!mat) {
    mat = (unsigned char *)R_Calloc((size_t)na * (size_t)nb, unsigned char);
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

  /* Allocate next-level filtered lists using R_Calloc/R_Free (safe across interrupts; pair_mat uses R_Calloc too) */
  int **next_open = (int **)R_Calloc((size_t)csp->gsize, int *);
  int *next_len = (int *)R_Calloc((size_t)csp->gsize, int);
  for (int k = 0; k < csp->gsize; k++) {
    if (avail[k]) {
      next_open[k] = (int *)R_Calloc((size_t)(cur_len[k] > 0 ? cur_len[k] : 1), int);
    } else {
      next_open[k] = NULL;
    }
    next_len[k] = cur_len[k];
  }

  int solved = 0;
  int n_j = cur_len[j];
  int *list_j = cur_open[j];
  for (int iv = 0; iv < n_j; iv++) {
    int v_local = list_j[iv];
    csp->tried++;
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

  for (int k = 0; k < csp->gsize; k++) {
    if (next_open[k]) R_Free(next_open[k]);
  }
  R_Free(next_open);
  R_Free(next_len);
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
        csp.pair_mat = (unsigned char **)R_Calloc((size_t)gsize * (size_t)gsize, unsigned char *);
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

        for (int p = 0; p < gsize * gsize; p++) {
          if (csp.pair_mat[p]) R_Free(csp.pair_mat[p]);
        }
        R_Free(csp.pair_mat);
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

  int sidx = scalar_i ? (ii[0] - 1) : 0;
  if (scalar_i && nj > 0 && (ii[0] == NA_INTEGER || sidx < 0 || sidx >= nc)) {
    Rf_error("c_box_pairs_overlap(): index i out of bounds");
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

SEXP c_box_overlaps_feature(SEXP s_xmin, SEXP s_xmax, SEXP s_ymin, SEXP s_ymax,
                            SEXP s_cx, SEXP s_cy, SEXP s_angle, SEXP s_ow, SEXP s_oh,
                            SEXP s_px, SEXP s_py, SEXP s_tol, SEXP s_bounds_checked) {
  int n = LENGTH(s_px);
  if (n < 3) return ScalarLogical(0);
  const double *px = REAL(s_px), *py = REAL(s_py);
  double tol = asReal(s_tol);
  int bounds_checked = asLogical(s_bounds_checked) == TRUE;
  double bxmin = asReal(s_xmin), bxmax = asReal(s_xmax);
  double bymin = asReal(s_ymin), bymax = asReal(s_ymax);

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
      return ScalarLogical(0);
    }
  }

  double cx = asReal(s_cx), cy = asReal(s_cy);
  double ang = asReal(s_angle);
  double hw = asReal(s_ow) * 0.5, hh = asReal(s_oh) * 0.5;
  double ca = cos(ang), sa = sin(ang);
  double hwt = hw + tol, hht = hh + tol;

  for (int i = 0; i < n; i++) {
    double dx = px[i] - cx, dy = py[i] - cy;
    double lx = dx * ca + dy * sa;
    double ly = -dx * sa + dy * ca;
    if (fabs(lx) <= hwt && fabs(ly) <= hht) return ScalarLogical(1);
  }

  double cxs[5], cys[5];
  static const double s1[4] = {-1.0, -1.0, 1.0, 1.0};
  static const double s2[4] = {-1.0, 1.0, 1.0, -1.0};
  for (int k = 0; k < 4; k++) {
    cxs[k] = cx + s1[k] * hw * ca - s2[k] * hh * sa;
    cys[k] = cy + s1[k] * hw * sa + s2[k] * hh * ca;
    if (c_pip(cxs[k], cys[k], n, px, py)) return ScalarLogical(1);
  }
  if (c_pip(cx, cy, n, px, py)) return ScalarLogical(1);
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
        if (ap >= -tol && ap <= 1.0 + tol) return ScalarLogical(1);
      }
    }
  }
  return ScalarLogical(0);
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
    double xlo = a.bx < a.ex ? a.bx : a.ex; if (a.xmin < xlo) xlo = a.xmin;
    double xhi = a.bx > a.ex ? a.bx : a.ex; if (a.xmax > xhi) xhi = a.xmax;
    double ylo = a.by < a.ey ? a.by : a.ey; if (a.ymin < ylo) ylo = a.ymin;
    double yhi = a.by > a.ey ? a.by : a.ey; if (a.ymax > yhi) yhi = a.ymax;
    a.exmin = xlo; a.exmax = xhi; a.eymin = ylo; a.eymax = yhi;

    b.bx = bbx[ib]; b.by = bby[ib]; b.ex = bex[ib]; b.ey = bey[ib];
    b.xmin = bxmin[ib]; b.xmax = bxmax[ib]; b.ymin = bymin[ib]; b.ymax = bymax[ib];
    xlo = b.bx < b.ex ? b.bx : b.ex; if (b.xmin < xlo) xlo = b.xmin;
    xhi = b.bx > b.ex ? b.bx : b.ex; if (b.xmax > xhi) xhi = b.xmax;
    ylo = b.by < b.ey ? b.by : b.ey; if (b.ymin < ylo) ylo = b.ymin;
    yhi = b.by > b.ey ? b.by : b.ey; if (b.ymax > yhi) yhi = b.ymax;
    b.exmin = xlo; b.exmax = xhi; b.eymin = ylo; b.eymax = yhi;

    out[i] = c_contour_contact_one(&a, &b, padding, clearance, env_pad);
  }
  UNPROTECT(1);
  return ans;
}
