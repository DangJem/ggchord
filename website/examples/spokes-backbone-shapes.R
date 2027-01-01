library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_sequence(guide = "none") +
  coord_spokes(inner_radius = 0.22, fit = "labels", clip = "off")

ggchord_fusion(list(
  line = base + geom_seq(aes(colour = seq_id), shape = "line", linewidth = 1.2) + labs(title = 'shape = "line"'),
  band = base + geom_seq(aes(fill = seq_id), shape = "band", thickness = 3.0, colour = "grey25") + labs(title = 'shape = "band"'),
  dbl = base + geom_seq(aes(colour = seq_id), shape = "double", thickness = 2.6) + labs(title = 'shape = "double"'),
  arr = base + geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1, marker_count = 3) + labs(title = "marker_count = 3")
)) +
  layout_fusion_grid(ncol = 2)
