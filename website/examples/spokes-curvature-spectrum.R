library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 90))
hits <- data.frame(
  seq_id = c("A", "B"), start = c(20, 30), end = c(50, 60),
  seq_id2 = c("B", "C"), start2 = c(25, 25), end2 = c(55, 55)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.48
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  neg = base + coord_spokes(inner_radius = 0.24, curvature = -0.25, fit = "labels", clip = "off") + labs(title = "curvature = -0.25"),
  flat = base + coord_spokes(inner_radius = 0.24, curvature = 0, fit = "labels", clip = "off") + labs(title = "curvature = 0"),
  pos = base + coord_spokes(inner_radius = 0.24, curvature = 0.25, fit = "labels", clip = "off") + labs(title = "curvature = 0.25")
)) +
  layout_fusion_grid(ncol = 3)
