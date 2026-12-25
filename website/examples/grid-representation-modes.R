library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "ACGT-ACGTA", S2 = "ACTT-ACGTA", S3 = "ACGT-ATGCA"),
  alphabet = "DNA", alignment_id = "rep"
)

make_p <- function(mode) {
  ggchord(aln) +
    geom_grid(representation = mode) +
    scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
    scale_colour_residue("DNA", palette = "nucleotide", guide = "none") +
    coord_grid(ratio = 1.0) +
    labs(title = paste0('representation = "', mode, '"'))
}

ggchord_fusion(
  panels = list(
    tt = make_p("tile_text"),
    ti = make_p("tile"),
    tx = make_p("text")
  ),
  layout = layout_fusion_grid(ncol = 1, gap = 3)
)
