library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 16) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  line = base + geom_seq(aes(colour = seq_id), shape = "line", linewidth = 1.2) +
    labs(title = 'shape = "line"'),
  band = base + geom_seq(aes(fill = seq_id), shape = "band", thickness = 3.2) +
    labs(title = 'shape = "band"'),
  double = base + geom_seq(aes(colour = seq_id), shape = "double", thickness = 2.4) +
    labs(title = 'shape = "double"'),
  markers = base + geom_seq_arrow(aes(colour = seq_id), marker_count = 4, linewidth = 1.2) +
    labs(title = "geom_seq_arrow(marker_count = 4)")
)) +
  layout_fusion_grid(ncol = 2)
