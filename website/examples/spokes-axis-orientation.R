library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(48000, 36000, 42000))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")

ggchord_fusion(list(
  horiz = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "horizontal")) + labs(title = '"horizontal"'),
  par = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "parallel")) + labs(title = '"parallel"'),
  perp = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "perpendicular")) + labs(title = '"perpendicular"')
)) +
  layout_fusion_grid(ncol = 3)
