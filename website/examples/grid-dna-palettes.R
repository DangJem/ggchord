library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "ACGTACGTNN-A", S2 = "AGGTACGTAC-A", S3 = "ACGTCCGTAA-T"),
  alphabet = "DNA", alignment_id = "dnapal"
)

make_p <- function(pal) {
  ggchord(aln) +
    geom_grid() +
    scale_fill_residue("DNA", palette = pal, guide = "none") +
    coord_grid(ratio = 1.0) +
    labs(title = paste0('palette = "', pal, '"'))
}

ggchord_fusion(
  panels = list(
    nuc = make_p("nucleotide"),
    bp = make_p("base_pairing"),
    pp = make_p("purine_pyrimidine")
  ),
  layout = layout_fusion_grid(ncol = 1, gap = 3)
)
