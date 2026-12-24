library(ggplot2)
library(ggchord)

# Compare probability-scaled and Shannon-bits sequence logos on the same protein block
aln <- as_ggchord_alignment(
  c(S1 = "GFGPGMTVETVV", S2 = "GFGPGMTVETIV", S3 = "GFGPGLTVETVV", S4 = "GFGPGLSVETIL"),
  alphabet = "AA", alignment_id = "core"
)

base_grid <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("AA", palette = "clustalx_static", guide = "none") +
  geom_consensus() +
  coord_grid(ratio = 1.0)

ggchord_fusion(
  panels = list(
    prob = base_grid + geom_logo(method = "probability") + labs(title = "method = 'probability'"),
    bits = base_grid + geom_logo(method = "bits") + labs(title = "method = 'bits'")
  ),
  layout = layout_fusion_grid(ncol = 1)
)
