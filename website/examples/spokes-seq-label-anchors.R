library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Alpha", "Beta", "Gamma"), length = c(100, 80, 90))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")

ggchord_fusion(list(
  end = base + geom_seq_label(aes(label = seq_id), anchor = "end",
                              label_layout = label_layout_fixed(offset_along = 6)) +
    labs(title = 'anchor = "end"'),
  center = base + geom_seq_label(aes(label = seq_id), anchor = "center",
                                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
    labs(title = 'anchor = "center"'),
  start = base + geom_seq_label(aes(label = seq_id), anchor = "start",
                                label_layout = label_layout_fixed(offset_along = -5)) +
    labs(title = 'anchor = "start"')
)) +
  layout_fusion_grid(ncol = 3)
