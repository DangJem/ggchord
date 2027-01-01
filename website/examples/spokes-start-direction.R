library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))
hits <- data.frame(
  seq_id = "A", start = c(20, 65), end = c(40, 80),
  seq_id2 = c("B", "C"), start2 = c(25, 10), end2 = c(45, 25)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  d0 = base + coord_spokes(start_angle = 0, direction = "clockwise", inner_radius = 0.22, fit = "labels", clip = "off") +
    labs(title = "start_angle = 0 (CW)"),
  d90 = base + coord_spokes(start_angle = 90, direction = "clockwise", inner_radius = 0.22, fit = "labels", clip = "off") +
    labs(title = "start_angle = 90 (CW)"),
  ccw = base + coord_spokes(start_angle = 0, direction = "counterclockwise", inner_radius = 0.22, fit = "labels", clip = "off") +
    labs(title = 'direction = "counterclockwise"')
)) +
  layout_fusion_grid(ncol = 3)
