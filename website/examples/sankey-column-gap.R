library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
hits <- data.frame(
  seq_id = c("A", "A"), start = c(15, 58), end = c(40, 82),
  seq_id2 = c("B", "B"), start2 = c(18, 52), end2 = c(42, 76)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.52
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 8)

ggchord_fusion(list(
  g14 = base + coord_sankey(column_gap = 14, fit = "labels", clip = "off") + labs(title = "column_gap = 14 mm"),
  g28 = base + coord_sankey(column_gap = 28, fit = "labels", clip = "off") + labs(title = "column_gap = 28 mm"),
  g46 = base + coord_sankey(column_gap = 46, fit = "labels", clip = "off") + labs(title = "column_gap = 46 mm")
)) +
  layout_fusion_grid(ncol = 3)
