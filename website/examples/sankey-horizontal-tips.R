library(ggchord)
library(ggplot2)

# Bundle nearby links and draw horizontal Sankey banks with directional tips
seqs <- genome_comparison_example$sequences
bundled <- bundle_ggchord_links(
  genome_comparison_example$links,
  sequences = seqs, bins = 12, min_bundle = 2
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = n_members),
    data = bundled, tip = "to", alpha = 0.6
  ) +
  geom_seq(aes(colour = seq_id), linewidth = 1.5) +
  geom_seq_label(aes(label = seq_id)) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(gap = 6) +
  coord_sankey(axis = "x", column_gap = 32, fit = "labels")
