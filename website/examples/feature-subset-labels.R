library(ggchord)
library(ggplot2)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
captions <- record$features |>
  filter(type == "CDS")

ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(
    aes(shape = feature_shape), data = record$features, id = "features",
    position = position_feature_avoid_overlap(side = "negative")
  ) +
  scale_shape_identity() +
  geom_feature_label(
    aes(label = anno), data = captions, anchor_layer = "features",
    label_layout = layout_label_repel(region = "outside", arrangement = "columns")
  ) +
  coord_circular(fit = "labels")
