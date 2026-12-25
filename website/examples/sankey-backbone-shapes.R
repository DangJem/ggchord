library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 34, fit = "labels", clip = "off")

ggchord_fusion(list(
  line = base + geom_seq(aes(colour = seq_id), shape = "line", linewidth = 1.2) + labs(title = 'shape = "line"'),
  band = base + geom_seq(aes(fill = seq_id), shape = "band", thickness = 3.0, colour = "grey25") + labs(title = 'shape = "band"'),
  dbl = base + geom_seq(aes(colour = seq_id), shape = "double", thickness = 2.6) + labs(title = 'shape = "double"'),
  arr = base + geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1, marker_count = 3) + labs(title = "marker_count = 3")
)) +
  layout_fusion_grid(ncol = 2)
