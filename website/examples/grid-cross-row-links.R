library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(Ref = "GGAATTCCATGCTAG", Mut1 = "GGAATTCCATGCGAG", Mut2 = "GGAA-TCCATGCTAG"),
  alphabet = "DNA", alignment_id = "xlink"
)

rib <- data.frame(
  seq_id = "Ref", row_id = "Ref", start = 3, end = 6,
  seq_id2 = "Mut2", row_id2 = "Mut2", start2 = 3, end2 = 8
)
ln <- data.frame(
  seq_id = "Ref", row_id = "Ref", pos = 12,
  seq_id2 = "Mut1", row_id2 = "Mut1", pos2 = 12
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_link_ribbon(
    aes(seq_id = seq_id, row_id = row_id, start = start, end = end,
        seq_id2 = seq_id2, row_id2 = row_id2, start2 = start2, end2 = end2),
    data = rib, coord_space = "column", fill = "#2B5C7A", alpha = 0.28, inherit.aes = FALSE
  ) +
  geom_link_line(
    aes(seq_id = seq_id, row_id = row_id, pos = pos,
        seq_id2 = seq_id2, row_id2 = row_id2, pos2 = pos2),
    data = ln, coord_space = "column", colour = "#B54F39", linewidth = 1.0, inherit.aes = FALSE
  ) +
  coord_grid(ratio = 1.0)
