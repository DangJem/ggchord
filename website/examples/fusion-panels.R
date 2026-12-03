library(ggchord)
library(ggplot2)
library(dplyr)

query <- "MT108731.1"
subject <- "MT118296.1"
overview <- ggchord(filter(seq_data_example, accver == query)) +
  geom_seq() +
  coord_circular()

detail <- ggchord(filter(seq_data_example, accver %in% c(query, subject))) +
  geom_seq(aes(colour = accver)) +
  coord_collinear(axis = "y")

ggchord_fusion(list(overview = overview, detail = detail)) +
  layout_fusion_grid(ncol = 2)
