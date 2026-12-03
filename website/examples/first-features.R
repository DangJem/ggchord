library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)
hit <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2]) |>
  slice_head(n = 1)
features <- gene_data_example |>
  filter(accver %in% ids) |>
  mutate(strand = source_strand)

ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  geom_gene(data = features) +
  coord_chord()
