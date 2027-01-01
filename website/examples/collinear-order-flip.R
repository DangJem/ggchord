library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
links <- data.frame(
  seq_id = c("A", "B"),
  start = c(15, 55),
  end = c(35, 75),
  seq_id2 = c("B", "C"),
  start2 = c(55, 15),
  end2 = c(75, 35)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none")

ggchord_fusion(list(
  raw = base +
    layout_sequences(order = c("A", "B", "C"), gap = 14) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Original order (A, B, C)"),
  fixed = base +
    layout_sequences(order = c("A", "B", "C"), orientation = c(A = 1, B = -1, C = 1), gap = 14) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Flipped middle row (B = -1)")
)) +
  layout_fusion_grid(ncol = 2)
