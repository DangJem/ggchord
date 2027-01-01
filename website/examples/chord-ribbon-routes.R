library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
links <- data.frame(
  seq_id = c("A", "A"), start = c(15, 55), end = c(35, 75),
  seq_id2 = c("B", "C"), start2 = c(20, 25), end2 = c(40, 45)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 14) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  curve = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, route = "curve", alpha = 0.5
  ) + labs(title = 'route = "curve"'),
  straight = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, route = "straight", alpha = 0.5
  ) + labs(title = 'route = "straight"'),
  corridor = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, route = "shared", alpha = 0.5
  ) + labs(title = 'route = "shared"')
)) +
  layout_fusion_grid(ncol = 3)
