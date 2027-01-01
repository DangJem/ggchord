library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Alpha", "Beta", "Gamma"), length = c(100, 75, 90))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 12) +
  coord_collinear(fit = "labels", clip = "off")

ggchord_fusion(list(
  start = base + geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.1,
                                label_layout = label_layout_fixed(offset = 0, offset_along = -2)) +
    labs(title = 'anchor = "start"'),
  center = base + geom_seq_label(aes(label = seq_id), anchor = "center",
                                 label_layout = label_layout_fixed(side = "positive", offset = 4)) +
    labs(title = 'anchor = "center"'),
  end = base + geom_seq_label(aes(label = seq_id), anchor = "end", hjust = -0.1,
                              label_layout = label_layout_fixed(offset = 0, offset_along = 2)) +
    labs(title = 'anchor = "end"')
)) +
  layout_fusion_grid(ncol = 3)
