library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(Ref = "GGAATTCCATGCTAG", Mut = "GGAA--CCATGCTAG"),
  alphabet = "DNA", alignment_id = "sp"
)

hl_col <- data.frame(seq_id = "Mut", row_id = "Mut", start = 3, end = 8)
hl_src <- data.frame(seq_id = "Mut", row_id = "Mut", start = 3, end = 6)

p_col <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_feature(aes(seq_id = seq_id, row_id = row_id, start = start, end = end),
               data = hl_col, coord_space = "column",
               fill = NA, colour = "#B54F39", linewidth = 1.2, inherit.aes = FALSE) +
  coord_grid(ratio = 1.0) +
  labs(title = 'coord_space = "column" (cols 3..8)')

p_src <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_feature(aes(seq_id = seq_id, row_id = row_id, start = start, end = end),
               data = hl_src, coord_space = "source",
               fill = NA, colour = "#187B77", linewidth = 1.2, inherit.aes = FALSE) +
  coord_grid(ratio = 1.0) +
  labs(title = 'coord_space = "source" (bases 3..6 = AACC)')

ggchord_fusion(list(col = p_col, src = p_src), layout = layout_fusion_grid(ncol = 1, gap = 3))
