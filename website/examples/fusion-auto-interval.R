library(ggplot2)
library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
window <- tibble(accver = "pUC19", start = 379L, end = 481L)
overview <- ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(data = record$features, fill = "#6FA89F") +
  coord_circular()

fusion_magnify_auto(overview, window, level = "feature",
                    layout = layout_fusion_grid(ncol = 1, gap = 5))
