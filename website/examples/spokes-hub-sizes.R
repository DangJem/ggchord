library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C", "D"), length = c(100, 90, 95, 85))
hits <- data.frame(
  seq_id = c("A", "B", "C"), start = c(15, 25, 20), end = c(40, 50, 45),
  seq_id2 = c("B", "C", "D"), start2 = c(20, 30, 15), end2 = c(45, 55, 40)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  r08 = base + coord_spokes(inner_radius = 0.08, fit = "labels", clip = "off") + labs(title = "inner_radius = 0.08"),
  r24 = base + coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off") + labs(title = "inner_radius = 0.24"),
  r42 = base + coord_spokes(inner_radius = 0.42, fit = "labels", clip = "off") + labs(title = "inner_radius = 0.42")
)) +
  layout_fusion_grid(ncol = 3)
