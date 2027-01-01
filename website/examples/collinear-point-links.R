library(ggchord)

ref <- data.frame(seq_id = c("Seq_A", "Seq_B"), length = c(100, 100))
pts <- data.frame(
  seq_id = "Seq_A", pos = c(18, 42, 75),
  seq_id2 = "Seq_B", pos2 = c(22, 48, 70),
  pair_type = c("Catalytic", "SNP anchor", "Motif")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = pair_type),
    data = pts, linewidth = 0.9, route = "curve",
    arrow = grid::arrow(length = grid::unit(2.2, "mm"), type = "closed")
  ) +
  geom_seq_arrow(linewidth = 1.2, colour = "grey30") +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  coord_collinear(fit = "labels", clip = "off")
