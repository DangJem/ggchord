library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("Long", "Med", "Short"), length = c(200, 100, 50))
hits <- data.frame(
  seq_id = c("Long", "Long"), start = c(20, 110), end = c(44, 134),
  seq_id2 = c("Med", "Short"), start2 = c(10, 10), end2 = c(34, 34)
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
  prop = base + layout_sequences(length_mode = "proportional", gap = 8) + labs(title = 'length_mode = "proportional"'),
  eq = base + layout_sequences(length_mode = "equal", gap = 8) + labs(title = 'length_mode = "equal"')
)) +
  layout_fusion_grid(ncol = 2)
