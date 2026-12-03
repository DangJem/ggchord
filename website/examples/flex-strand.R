library(ggchord)
library(ggplot2)
library(dplyr)

reference <- filter(seq_data_example, accver == "OR222515.1")
cds <- gene_data_example |>
  filter(accver == "OR222515.1", start %in% c(2624, 19246)) |>
  mutate(strand = source_strand, offset_mm = if_else(strand == "+", 5, -9))

ggchord(reference) +
  geom_seq() +
  geom_gene(
    aes(position_offset = offset_mm), data = filter(cds, strand == "+"),
    position = position_feature_offset(), thickness = 2
  ) +
  geom_gene(
    aes(position_offset = offset_mm), data = filter(cds, strand == "-"),
    position = position_feature_offset(), thickness = 5
  ) +
  coord_circular()
