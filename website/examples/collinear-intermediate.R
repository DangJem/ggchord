library(ggplot2)
library(dplyr)
library(ggchord)

keep <- c("MT108731.1", "MT118296.1", "OQ646790.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% keep, (end - start + 1) >= 1200)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = keep, orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1), gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, id = "hits", alpha = 0.5
  ) +
  geom_seq_arrow(linewidth = 1.0) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_seq_label(
    aes(label = seq_id), anchor = "start",
    label_layout = label_layout_fixed(side = "positive", offset = 9)
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  coord_collinear(fit = "labels", clip = "off")
