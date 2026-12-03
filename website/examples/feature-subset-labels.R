library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "R", length = 100)
features <- data.frame(
  accver = "R", feature_id = c("Left interval", "Middle interval", "Right interval"),
  start = c(12, 24, 32), end = c(30, 38, 55)
)

ggchord(reference) +
  geom_seq() +
  geom_feature(
    data = features, id = "features",
    position = position_feature_avoid_overlap(side = "negative")
  ) +
  geom_feature_label(
    aes(label = feature_id), data = features[c(1, 3), ], anchor_layer = "features",
    label_layout = layout_label_repel(region = "outside", arrangement = "columns")
  ) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular(fit = "labels")
