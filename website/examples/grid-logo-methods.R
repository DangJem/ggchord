library(ggchord)
library(ggplot2)

# Compare probability-scaled and Shannon-bits sequence logos on the same protein block
aln <- as_ggchord_alignment(
  c(S1 = "GFGPGMTVETVV", S2 = "GFGPGMTVETIV", S3 = "GFGPGLTVETVV", S4 = "GFGPGLSVETIL"),
  alphabet = "AA", alignment_id = "core"
)
cells <- alignment_cells(aln)

base_grid <- ggchord(
  cells,
  aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
      letter = letter, alphabet = alphabet, alignment_id = alignment_id)
) +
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
