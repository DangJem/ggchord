library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)

features <- gene_data_example |>
  filter(accver %in% ids) |>
  mutate(strand = source_strand, feature_id = paste(accver, start, sep = ":"))

hits <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2])

marked <- features |>
  group_by(accver) |>
  slice_min(start, n = 1, with_ties = FALSE) |>
  ungroup()

ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(aes(fill = pident), data = hits, id = "matches") +
  geom_gene(aes(fill = strand), data = features, id = "coding") +
  geom_gene_label(
    aes(label = start), data = marked, anchor_layer = "coding"
  ) +
  scale_for(scale_fill_pident(), layers = "matches") +
  scale_for(scale_fill_strand(), layers = "coding") +
  coord_chord(fit = "labels")
