library(ggplot2)
library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pETDuet-1"]]
promoter <- record$features |>
  filter(cross_origin, anno == "T7 promoter")

ggchord(record$seq_data) +
  geom_seq(geometry = "double") +
  geom_feature(data = promoter, fill = "#39747D", thickness = 5) +
  geom_seq_label_center(aes(label = accver)) +
  scale_seq_continuous(name = NULL, breaks = c(1, 1000, 2000, 3000, 4000, 5000)) +
  coord_circular()
