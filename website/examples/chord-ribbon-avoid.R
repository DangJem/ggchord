library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C", "D"), length = c(100, 90, 100, 90))
links <- data.frame(
  seq_id = c("A", "B"), start = c(25, 25), end = c(55, 55),
  seq_id2 = c("C", "D"), start2 = c(25, 25), end2 = c(55, 55)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.4) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 14) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  plain = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, avoid = "none", gap = 0, alpha = 0.45
  ) + labs(title = 'avoid = "none", gap = 0'),
  offset = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, avoid = "smooth", gap = 2.0, alpha = 0.45,
    position = position_offset_ends(offset = -4, offset2 = -4)
  ) + labs(title = 'avoid = "smooth", offset_ends = -4 mm')
)) +
  layout_fusion_grid(ncol = 2)
