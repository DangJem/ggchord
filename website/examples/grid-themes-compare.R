library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(Ref = "GFGPGMTVETVV", S2 = "GFGPGMTVETIV", S3 = "GFGPGLTVETVV"),
  alphabet = "AA", alignment_id = "th"
)

make_p <- function(th, title) {
  ggchord(aln) +
    geom_grid() +
    scale_fill_residue("AA", palette = "chemistry", guide = "none") +
    geom_consensus() +
    coord_grid(ratio = 1.0) +
    th +
    labs(title = title)
}

ggchord_fusion(
  panels = list(
    min = make_p(theme_ggchord_minimal(), "theme_ggchord_minimal()"),
    pub = make_p(theme_ggchord_publication(), "theme_ggchord_publication()"),
    dk = make_p(theme_ggchord_dark(), "theme_ggchord_dark()")
  ),
  layout = layout_fusion_grid(ncol = 1, gap = 3)
)
