library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
features <- record$features |>
  filter(type %in% c("CDS", "primer_bind", "misc_feature"))

ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(
    data = features, fill = "#2B7580",
    position = position_feature_avoid_overlap(side = "negative")
  ) +
  coord_circular()
