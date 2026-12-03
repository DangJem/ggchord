library(ggplot2)
library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
window <- tibble(accver = "pUC19", start = 379L, end = 481L)
overview <- ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(data = record$features, fill = "#6FA89F") +
  coord_circular()

primers <- record$features |>
  filter(type == "primer_bind")
detail <- ggchord(record$seq_data) +
  layout_sequences(windows = mutate(window, instance_id = "primer-window")) +
  geom_seq() +
  geom_primer(data = primers, fill = "#715491") +
  coord_collinear()

fusion_magnify_manual(overview, detail, window,
                      layout = layout_fusion_grid(ncol = 1, gap = 5))
