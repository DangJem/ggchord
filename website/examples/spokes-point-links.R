library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 85))
pts <- data.frame(
  seq_id = c("A", "A", "B"), pos = c(20, 62, 48),
  seq_id2 = c("B", "C", "C"), pos2 = c(28, 35, 65),
  pair_type = c("Catalytic", "SNP anchor", "Motif")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = pair_type),
    data = pts, linewidth = 0.9, route = "curve",
    arrow = grid::arrow(length = grid::unit(2.2, "mm"), type = "closed")
  ) +
  geom_seq_arrow(linewidth = 1.1, colour = "grey30") +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  coord_spokes(inner_radius = 0.25, fit = "labels", clip = "off")
