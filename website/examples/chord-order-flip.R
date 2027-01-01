library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 80))
links <- data.frame(
  seq_id = c("A", "A"), start = c(15, 65), end = c(35, 85),
  seq_id2 = c("B", "C"), start2 = c(55, 10), end2 = c(75, 30)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 4)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  raw = base + labs(title = "Original order (A, B, C)"),
  flipped = base +
    layout_sequences(order = c("A", "C", "B"), orientation = c(A = 1, B = -1, C = 1)) +
    labs(title = "Reordered + B reversed")
)) +
  layout_fusion_grid(ncol = 2)
