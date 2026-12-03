library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
primers <- record$features |>
  filter(type == "primer_bind")
cut <- record$sites |>
  filter(enzyme == "EcoRI")
window <- tibble(instance_id = "M13", accver = "pUC19", start = 370, end = 490)

ggchord(record$seq_data) +
  layout_sequences(windows = window) +
  geom_seq() +
  geom_primer(data = primers) +
  geom_restriction_site(data = cut, size = 5) +
  coord_collinear()
