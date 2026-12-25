library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "DEKRHSTNQGPAVILMFYW", S2 = "EDKRHSTNQGPAVILMFYW"),
  alphabet = "AA", alignment_id = "aapal"
)

make_p <- function(pal) {
  ggchord(aln) +
    geom_grid() +
    scale_fill_residue("AA", palette = pal, guide = "none") +
    coord_grid(ratio = 1.0) +
    labs(title = paste0('palette = "', pal, '"'))
}

ggchord_fusion(
  panels = list(
    ch = make_p("chemistry"),
    cl = make_p("clustalx_static"),
    ty = make_p("taylor")
  ),
  layout = layout_fusion_grid(ncol = 1, gap = 3)
)
