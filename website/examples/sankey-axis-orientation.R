library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(48000, 36000))
base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 36, curvature = 0.14, fit = "labels", clip = "off")

ggchord_fusion(list(
  horiz = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "horizontal")) + labs(title = '"horizontal"'),
  par = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "parallel")) + labs(title = '"parallel"'),
  perp = base + scale_seq_continuous(labels = scales::label_comma(), guide = guide_seq_axis(orientation = "perpendicular")) + labs(title = '"perpendicular"')
)) +
  layout_fusion_grid(ncol = 3)
