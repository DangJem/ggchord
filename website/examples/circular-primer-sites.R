library(ggplot2)
library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
primers <- record$features |>
  filter(type == "primer_bind")
cut <- record$sites |>
  filter(enzyme == "EcoRI")

ggchord(record$seq_data) +
  geom_seq(geometry = "double") +
  geom_primer(data = primers, fill = "#715491", thickness = 4) +
  geom_restriction_site(data = cut, colour = "#984333", size = 6) +
  geom_seq_label_center(aes(label = accver)) +
  coord_circular()
