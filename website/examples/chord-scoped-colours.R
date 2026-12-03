library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)

features <- gene_data_example |>
  filter(accver %in% ids) |>
  transmute(accver, start, end, strand = source_strand, anno) |>
  mutate(feature_id = paste(accver, start, end, sep = ":"))

hits <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2])

marked <- features |>
  group_by(accver) |>
  slice_min(start, n = 1, with_ties = FALSE) |>
  ungroup()

ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(aes(fill = pident), data = hits, id = "matches") +
  geom_gene(
    aes(fill = strand), data = features, id = "coding",
    position = position_feature_by_strand()
  ) +
  geom_gene_label(
    aes(label = start), data = marked, anchor_layer = "coding",
    label_layout = layout_label_repel(), size = 3
  ) +
  scale_for(scale_fill_pident(), layers = "matches") +
  scale_for(scale_fill_strand(), layers = "coding") +
  coord_chord(fit = "labels")
