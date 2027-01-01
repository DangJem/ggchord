library(ggchord)
library(dplyr)

seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% c("MT108731.1", "MT118296.1")) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% seqs$seq_id, (end - start + 1) >= 900) |>
  group_by(seq_id) |>
  slice_head(n = 4) |>
  ungroup() |>
  mutate(feature_id = paste(seq_id, start, end, sep = "_"))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, label = anno),
    data = genes, layer = "genes", size = 2.8,
    leader = "elbow", segment_linetype = "auto",
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 14, padding = 2,
      fit = "wrap", wrap = 18, max_lines = 2
    )
  ) +
  scale_colour_sequence(guide = "none") +
  scale_fill_strand() +
  coord_chord(fit = "labels", clip = "off")
