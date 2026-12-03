library(ggplot2)
library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
cut <- record$sites |>
  filter(enzyme == "EcoRI")
window <- tibble(instance_id = "eco", accver = "pUC19", start = 394L, end = 403L)

ggchord(record$seq_data) +
  layout_sequences(windows = window) +
  geom_seq_region(data = select(cut, accver, start, end),
                  fill = "#9BC3B7", thickness = 5) +
  geom_seq() +
  geom_site(data = select(cut, accver, pos), shape = "point", size = 2) +
  geom_restriction_site(data = cut, colour = "#984333", size = 6) +
  scale_seq_continuous(breaks = 394:403, guide = guide_seq_axis(check.overlap = FALSE)) +
  coord_collinear()
