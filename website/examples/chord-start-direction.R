library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))
hit <- data.frame(seq_id = "A", start = 15, end = 40, seq_id2 = "B", start2 = 20, end2 = 45)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 4)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  ccw = base + coord_chord(start_angle = 0, direction = "counterclockwise", fit = "labels") +
    labs(title = "start_angle = 0, counterclockwise"),
  rot = base + coord_chord(start_angle = 90, direction = "clockwise", fit = "labels") +
    labs(title = "start_angle = 90, clockwise")
)) +
  layout_fusion_grid(ncol = 2)
