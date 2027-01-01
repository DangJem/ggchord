library(ggchord)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
genes <- genome_comparison_example$features |>
  filter(seq_id %in% keep, (end - start + 1) >= 900) |>
  group_by(seq_id) |>
  slice_head(n = 4) |>
  ungroup() |>
  mutate(feature_id = paste(seq_id, start, end, sep = "_"))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 26) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, label = anno),
    data = genes, layer = "genes", size = 2.7,
    leader = "elbow", segment_linetype = "auto",
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 10, padding = 1.8,
      fit = "wrap", wrap = 18, max_lines = 2
    )
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.1) +
  scale_colour_sequence(guide = "none") +
  scale_fill_strand() +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_collinear(fit = "labels", clip = "off")
