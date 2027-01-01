#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP c_callout_path_contacts(SEXP, SEXP);
extern SEXP c_pack_contour_words(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_route_targets_blocked(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                    SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_route_shortest_dijkstra(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                      SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_box_pairs_overlap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP);
extern SEXP c_box_overlaps_feature(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP, SEXP, SEXP);
extern SEXP c_boxes_overlap_features(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_arc_clear_bounds(SEXP, SEXP, SEXP);
extern SEXP c_inner_glyph_routes(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_inner_glyph_route(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_inner_leaders_cross(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_inner_leader_hits(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_contour_order_edges(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_arc_slots_body_hits(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_ribbon_mesh_rasterize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                    SEXP, SEXP, SEXP, SEXP);
extern SEXP c_iupac_scan_all(SEXP, SEXP, SEXP);
extern SEXP c_semi_global_adist(SEXP, SEXP);
extern SEXP c_semi_global_adist_ends(SEXP, SEXP);
extern SEXP c_dedup_links_group(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_perimeter_line_hits_box(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_contour_legs_blocked(SEXP, SEXP);
extern SEXP c_contour_fans_clear(SEXP);
extern SEXP c_contour_contact(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                              SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP c_choose_callout_beam(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                  SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                  SEXP, SEXP, SEXP, SEXP);
extern SEXP c_protein_ungapped_hits(SEXP, SEXP, SEXP, SEXP);
extern SEXP c_protein_gapped_windows(SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"c_callout_path_contacts",   (DL_FUNC) &c_callout_path_contacts,   2},
  {"c_pack_contour_words",      (DL_FUNC) &c_pack_contour_words,      15},
  {"c_route_targets_blocked",   (DL_FUNC) &c_route_targets_blocked,   13},
  {"c_route_shortest_dijkstra", (DL_FUNC) &c_route_shortest_dijkstra, 11},
  {"c_box_pairs_overlap",       (DL_FUNC) &c_box_pairs_overlap,       21},
  {"c_box_overlaps_feature",    (DL_FUNC) &c_box_overlaps_feature,    13},
  {"c_boxes_overlap_features",  (DL_FUNC) &c_boxes_overlap_features,   6},
  {"c_arc_clear_bounds",        (DL_FUNC) &c_arc_clear_bounds,       3},
  {"c_inner_glyph_routes",      (DL_FUNC) &c_inner_glyph_routes,     10},
  {"c_inner_glyph_route",       (DL_FUNC) &c_inner_glyph_route,      10},
  {"c_inner_leaders_cross",     (DL_FUNC) &c_inner_leaders_cross,     8},
  {"c_inner_leader_hits",       (DL_FUNC) &c_inner_leader_hits,       8},
  {"c_contour_order_edges",     (DL_FUNC) &c_contour_order_edges,    5},
  {"c_arc_slots_body_hits",      (DL_FUNC) &c_arc_slots_body_hits,     7},
  {"c_ribbon_mesh_rasterize",   (DL_FUNC) &c_ribbon_mesh_rasterize,   13},
  {"c_iupac_scan_all",          (DL_FUNC) &c_iupac_scan_all,           3},
  {"c_semi_global_adist",       (DL_FUNC) &c_semi_global_adist,        2},
  {"c_semi_global_adist_ends",  (DL_FUNC) &c_semi_global_adist_ends,   2},
  {"c_dedup_links_group",       (DL_FUNC) &c_dedup_links_group,       11},
  {"c_perimeter_line_hits_box", (DL_FUNC) &c_perimeter_line_hits_box,  8},
  {"c_contour_legs_blocked",     (DL_FUNC) &c_contour_legs_blocked,     2},
  {"c_contour_fans_clear",       (DL_FUNC) &c_contour_fans_clear,       1},
  {"c_contour_contact",         (DL_FUNC) &c_contour_contact,         18},
  {"c_choose_callout_beam",     (DL_FUNC) &c_choose_callout_beam,     20},
  {"c_protein_ungapped_hits",   (DL_FUNC) &c_protein_ungapped_hits,    4},
  {"c_protein_gapped_windows",  (DL_FUNC) &c_protein_gapped_windows,   3},
  {NULL, NULL, 0}
};

void R_init_ggchord(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
