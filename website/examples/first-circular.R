library(ggchord)
library(ggplot2)

record <- flagship_circular_example$references[["pUC19"]]

ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(
    aes(shape = feature_shape), data = record$features,
    position = position_feature_avoid_overlap(side = "negative")
  ) +
  scale_shape_identity() +
  coord_circular()
