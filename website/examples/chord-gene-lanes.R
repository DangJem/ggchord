library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1", "OR222515.1")
reference <- seq_data_example |>
  filter(accver %in% ids)

features <- gene_data_example |>
  filter(accver %in% ids) |>
  mutate(strand = source_strand)

ggchord(reference) +
  geom_seq() +
  geom_gene(
    aes(fill = strand), data = features,
    position = position_feature_by_strand()
  ) +
  scale_fill_strand() +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  coord_chord()
