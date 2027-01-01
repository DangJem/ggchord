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
  layout_sequences(order = keep, orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1)) +
  layout_track(id = "gene_cov", side = "positive", thickness = 6.5, gap = 2.5, axis_position = "start") +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, id = "hits", avoid = "smooth", alpha = 0.48
  ) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_track_area(
    aes(seq_id = seq_id, start = start, end = end),
    data = genes, track = "gene_cov", stat = "coverage", binwidth = 5000,
    fill = "#4E8BA6", alpha = 0.45, colour = "#2A6B8F", linewidth = 0.6
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 16)) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_y_continuous("CDS cov", limits = c(0, 1)), tracks = "gene_cov") +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_spokes(start_angle = 25, inner_radius = 0.25, fit = "labels", clip = "off")
