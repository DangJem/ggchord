library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 100))
links <- data.frame(
  seq_id = c("A", "A"), start = c(15, 60), end = c(35, 80),
  seq_id2 = c("B", "C"), start2 = c(35, 50), end2 = c(55, 70)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 4)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 14) +
  coord_collinear(fit = "labels", clip = "off")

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
  shared = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, route = "shared", alpha = 0.5
  ) + labs(title = 'route = "shared"')
)) +
  layout_fusion_grid(ncol = 3)
