library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
features <- data.frame(
  seq_id = "R", feature_id = c("Left interval", "Middle interval", "Right interval"),
  start = c(12, 24, 32), end = c(30, 38, 55)
)

named_features <- features[c(1, 3), ]
# @step names data named_features[c("feature_id", "start", "end")]

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, feature_id = feature_id),
    data = features, id = "features",
    position = position_lanes(side = "negative")
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = feature_id), data = named_features, layer = "features",
    label_layout = label_layout_repel(region = "outside", arrangement = "columns")
  ) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular(fit = "labels")
