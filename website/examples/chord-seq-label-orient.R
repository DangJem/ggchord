library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Seq_A", "Seq_B", "Seq_C"), length = c(100, 85, 75))
base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 16) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  tang = base + geom_seq_label(
    aes(label = seq_id),
    label_layout = label_layout_fixed(orientation = "tangent", side = "positive", offset = 5)
  ) + labs(title = 'orientation = "tangent"'),
  rad = base + geom_seq_label(
    aes(label = seq_id),
    label_layout = label_layout_fixed(orientation = "normal", side = "positive", offset = 5)
  ) + labs(title = 'orientation = "normal"'),
  horiz = base + geom_seq_label(
    aes(label = seq_id),
    label_layout = label_layout_fixed(orientation = "horizontal", side = "negative", offset = 6)
  ) + labs(title = 'horizontal (inside)')
)) +
  layout_fusion_grid(ncol = 3)
