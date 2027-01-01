library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 90))
hit <- data.frame(seq_id = "A", start = 20, end = 50, seq_id2 = "B", start2 = 25, end2 = 55)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 4)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 14)

ggchord_fusion(list(
  c1 = base + coord_chord(curvature = 1, fit = "labels") + labs(title = "curvature = 1 (arc)"),
  c05 = base + coord_chord(curvature = 0.5, fit = "labels") + labs(title = "curvature = 0.5"),
  c0 = base + coord_chord(curvature = 0, fit = "labels") + labs(title = "curvature = 0 (line)"),
  cn = base + coord_chord(curvature = -0.65, fit = "labels") + labs(title = "curvature = -0.65 (concave)")
)) +
  layout_fusion_grid(ncol = 2)
