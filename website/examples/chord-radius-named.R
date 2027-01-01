library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
links <- data.frame(
  seq_id = c("A", "B"), start = c(20, 15), end = c(45, 40),
  seq_id2 = c("B", "C"), start2 = c(45, 25), end2 = c(70, 50)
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
  layout_sequences(gap = 14)

ggchord_fusion(list(
  uniform = base + coord_chord(radius = 1, fit = "labels") +
    labs(title = "Uniform radius = 1"),
  named = base + coord_chord(radius = c(A = 1.08, B = 0.72, C = 1.0), fit = "labels") +
    labs(title = "Named radius (B = 0.72, A = 1.08)")
)) +
  layout_fusion_grid(ncol = 2)
