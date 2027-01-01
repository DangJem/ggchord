library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- genome_comparison_example$sequences |> select(seq_id, length)
hits <- genome_comparison_example$links
sug <- suggest_sequence_layout(seqs, hits)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = sug$order, orientation = sug$orientation, gap = 16) +
  stat_link_density(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        alpha = ggplot2::after_stat(density)),
    data = hits, bins = 24, normalization = "pair_max", fill = "#C97C4B"
  ) +
  stat_link_bundle(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        fill = ggplot2::after_stat(n_members)),
    data = hits, bins = 12, min_bundle = 2, alpha = 0.65
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_continuous(name = "Hits / bundle") +
  scale_alpha_continuous(name = "Density", range = c(0.1, 0.45), guide = "none") +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_collinear(fit = "labels", clip = "off")
