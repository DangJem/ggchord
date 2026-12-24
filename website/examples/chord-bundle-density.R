library(ggchord)
library(ggplot2)

# Suggest an order and display orientation that reduces chord crossings
seqs <- genome_comparison_example$sequences
links <- genome_comparison_example$links
order_hint <- suggest_sequence_layout(seqs, links)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = order_hint$order, orientation = order_hint$orientation) +
  stat_link_bundle(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = after_stat(n_members)),
    data = links, bins = 12, min_bundle = 2, alpha = 0.7
  ) +
  stat_link_density(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, alpha = after_stat(density)),
    data = links, bins = 24, normalization = "pair_max", fill = "#C96A42"
  ) +
  scale_alpha_continuous(range = c(0.08, 0.35)) +
  geom_seq(linewidth = 1.4) +
  geom_seq_label(aes(label = seq_id), label_layout = label_fixed(side = "positive", offset = 5)) +
  scale_seq_continuous(guide = "none") +
  coord_chord(angular_gap = 12, fit = "labels", clip = "off")
