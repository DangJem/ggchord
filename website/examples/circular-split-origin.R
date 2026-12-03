library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pETDuet-1"]]
promoter <- record$features |>
  filter(cross_origin, anno == "T7 promoter")

ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(data = promoter) +
  scale_seq_continuous(breaks = c(1, 1000, 2000, 3000, 4000, 5000)) +
  coord_circular()
