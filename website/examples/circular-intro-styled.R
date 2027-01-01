library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pMini", length = 2400) |>
  as_ggchord_seq(topology = "circular")
feats <- data.frame(
  seq_id = "pMini",
  feature_id = c("ori", "ampR", "lacZ", "prom"),
  start = c(100, 620, 1480, 1380),
  end = c(520, 1280, 2120, 1460),
  strand = c("+", "-", "+", "+"),
  type = c("Origin", "Resistance", "Marker", "Promoter")
)

ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.6, colour = "grey30") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = type),
    data = feats, id = "feats", thickness = 3.2,
    position = position_lanes(side = "inside", clearance = 2.0, lane_gap = 1.2)
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = feature_id),
    data = feats, layer = "feats", size = 3.2,
    label_layout = label_layout_repel(region = "outside", offset = 5)
  ) +
  geom_seq_label_circle_center(aes(label = paste0(seq_id, "\n", length, " bp"))) +
  scale_fill_manual(
    name = "Feature",
    values = c(Origin = "#D59B17", Resistance = "#B54F39", Marker = "#2A837C", Promoter = "#4E8BA6")
  ) +
  scale_seq_continuous(breaks = c(1, 600, 1200, 1800), labels = scales::label_comma()) +
  coord_circular(radius = 0.86, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
