library(ggchord)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1", "OQ646790.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% keep, (end - start + 1) >= 1200)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = keep, orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, id = "hits", avoid = "smooth", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(side = "positive", offset = 8, offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_spokes(start_angle = 30, inner_radius = 0.25, fit = "labels", clip = "off")
