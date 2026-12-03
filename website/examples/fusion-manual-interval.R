library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
window <- tibble(accver = "pUC19", start = 379, end = 481)
overview <- ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(data = record$features) +
  coord_circular()

primers <- record$features |>
  filter(type == "primer_bind")
detail <- ggchord(record$seq_data) +
  geom_seq() +
  geom_primer(data = primers) +
  layout_sequences(windows = mutate(window, instance_id = "primer-window")) +
  coord_collinear()

fusion_magnify_manual(overview, detail, window)
