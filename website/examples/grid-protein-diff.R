library(ggchord)

# Highlight protein substitutions against a reference row using dot-diff mode
aln <- as_ggchord_alignment(
  c(
    Ref  = "MVTVEEVRKAQRAEGPATVMAIGT",
    Seq2 = "MVTVEEVRKAQRAEGPATILAIGT",
    Seq3 = "M-TVEEIRKAQRAEGPATVMAVGT",
    Seq4 = "MVTADEVRKAQRAEGPATIMAIGT"
  ),
  alphabet = "AA", alignment_id = "motif"
)
cells <- alignment_cells(aln)

ggchord(
  cells,
  aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
      letter = letter, alphabet = alphabet, alignment_id = alignment_id)
) +
  geom_grid(reference = "Ref") +
  scale_fill_residue("AA", palette = "chemistry", guide = "none") +
  geom_consensus() +
  layout_grid(order = c("Ref", "Seq2", "Seq3", "Seq4"), columns_per_line = 12, block_gap = 5) +
  coord_grid(ratio = 1.0)
