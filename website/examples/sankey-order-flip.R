library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 100, 90))
hits <- data.frame(
  seq_id = c("A", "B"), start = c(15, 15), end = c(40, 35),
  seq_id2 = c("B", "C"), start2 = c(55, 20), end2 = c(80, 40)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  coord_sankey(column_gap = 36, fit = "labels", clip = "off")

ggchord_fusion(list(
  raw = base + layout_sequences(order = c("A", "B", "C"), gap = 8) + labs(title = "Default orientation"),
  flipped = base + layout_sequences(order = c("A", "B", "C"), orientation = c(A = 1, B = -1, C = 1), gap = 8) + labs(title = "B reversed (1..L kept)")
)) +
  layout_fusion_grid(ncol = 2)
