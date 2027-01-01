library(ggchord)
library(ggplot2)

seqs <- genome_comparison_example$sequences
links <- genome_comparison_example$links
hint <- suggest_sequence_layout(seqs, links)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = links, alpha = 0.4
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(orientation = "tangent", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels", clip = "off")

ggchord_fusion(list(
  raw = base + layout_sequences(
    order = c("MT108731.1", "OQ646790.1", "MT118296.1", "OR222515.1"),
    orientation = c(MT108731.1 = 1, OQ646790.1 = -1, MT118296.1 = 1, OR222515.1 = -1),
    gap = 12
  ) + labs(title = "Scrambled order & reversed"),
  opt = base + layout_sequences(order = hint$order, orientation = hint$orientation, gap = 12) +
    labs(title = "suggest_sequence_layout()")
)) +
  layout_fusion_grid(ncol = 2)
