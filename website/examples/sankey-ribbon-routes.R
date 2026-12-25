library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
hits <- data.frame(
  seq_id = c("A", "A"), start = c(18, 56), end = c(40, 78),
  seq_id2 = c("B", "B"), start2 = c(48, 16), end2 = c(70, 38)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 40, fit = "labels", clip = "off")

ggchord_fusion(list(
  curve = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, route = "curve", alpha = 0.5
  ) + labs(title = 'route = "curve"'),
  straight = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, route = "straight", alpha = 0.5
  ) + labs(title = 'route = "straight"')
)) +
  layout_fusion_grid(ncol = 2)
