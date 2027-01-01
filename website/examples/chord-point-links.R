library(ggchord)
library(ggplot2)
library(grid)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
pts <- data.frame(
  seq_id = c("A", "A", "B"), pos = c(20, 72, 35),
  seq_id2 = c("B", "C", "C"), pos2 = c(40, 18, 60),
  pair_type = c("ortholog", "ortholog", "motif")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = pair_type),
    data = pts, route = "curve", linewidth = 0.9,
    arrow = arrow(length = unit(2.2, "mm"), type = "closed")
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_manual(name = "Link type", values = c(ortholog = "#2A837C", motif = "#C84B3B")) +
  coord_chord(fit = "labels")
