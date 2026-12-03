library(ggchord)
library(tibble)

record <- flagship_circular_example$references[["pUC19"]]
window <- tibble(accver = "pUC19", start = 379, end = 481)
overview <- ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(data = record$features) +
  coord_circular()

fusion_magnify_auto(overview, window, level = "feature")
