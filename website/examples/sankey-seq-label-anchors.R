library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("Alpha", "Beta"), length = c(100, 85))
base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 36, fit = "labels", clip = "off")

ggchord_fusion(list(
  start = base + geom_seq_label(aes(label = seq_id), anchor = "start",
                                label_layout = label_layout_fixed(offset_along = -4)) +
    labs(title = 'anchor = "start"'),
  center = base + geom_seq_label(aes(label = seq_id), anchor = "center",
                                 label_layout = label_layout_fixed(side = "negative", offset = 5)) +
    labs(title = 'anchor = "center"'),
  end = base + geom_seq_label(aes(label = seq_id), anchor = "end",
                              label_layout = label_layout_fixed(offset_along = 5)) +
    labs(title = 'anchor = "end"')
)) +
  layout_fusion_grid(ncol = 3)
