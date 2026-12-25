library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
pts <- data.frame(
  seq_id = c("A", "A", "B"), pos = c(20, 62, 48),
  seq_id2 = c("B", "B", "A"), pos2 = c(28, 70, 35),
  pair_type = c("Catalytic", "SNP anchor", "Motif")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = pair_type),
    data = pts, linewidth = 0.95, route = "curve",
    arrow = grid::arrow(length = grid::unit(2.4, "mm"), type = "closed")
  ) +
  geom_seq_arrow(linewidth = 1.1, colour = "grey30") +
  geom_seq_label(aes(label = seq_id)) +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 46, fit = "labels", clip = "off")
