library(ggchord)
library(ggplot2)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1", "OQ646790.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% keep)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, id = "hits", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  layout_track("gene_cov", side = "positive", thickness = 9, gap = 3) +
  stat_coverage(
    aes(seq_id = seq_id, start = start, end = end),
    data = genes, track = "gene_cov", binwidth = 5000,
    fill = "#2A837C", alpha = 0.8
  ) +
  scale_for(scale_y_continuous("CDS cov."), tracks = "gene_cov") +
  scale_for(scale_fill_identity_pct(), layers = "hits") +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(orientation = "tangent", side = "positive", offset = 15)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels", clip = "off")
