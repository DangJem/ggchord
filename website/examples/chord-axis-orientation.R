library(ggchord)
library(ggplot2)
library(scales)

ref <- data.frame(seq_id = c("Phage_A", "Phage_B"), length = c(48000, 36000))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 16) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  horiz = base + scale_seq_continuous(
    labels = label_comma(),
    guide = guide_seq_axis(orientation = "horizontal")
  ) + labs(title = 'orientation = "horizontal"'),
  tang = base + scale_seq_continuous(
    labels = label_comma(),
    guide = guide_seq_axis(orientation = "parallel")
  ) + labs(title = 'orientation = "parallel"'),
  rad = base + scale_seq_continuous(
    labels = label_comma(),
    guide = guide_seq_axis(orientation = "perpendicular")
  ) + labs(title = 'orientation = "perpendicular"')
)) +
  layout_fusion_grid(ncol = 3)
