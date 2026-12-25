library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 16) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  pos = base + scale_seq_continuous(guide = guide_seq_axis(side = "positive")) +
    labs(title = 'side = "positive" (outside)'),
  neg = base + scale_seq_continuous(guide = guide_seq_axis(side = "negative")) +
    labs(title = 'side = "negative" (inside)'),
  none = base + scale_seq_continuous(guide = "none") +
    labs(title = 'guide = "none"')
)) +
  layout_fusion_grid(ncol = 3)
