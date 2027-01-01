library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pPri", length = 1000) |> as_ggchord_seq(topology = "circular")
feats <- data.frame(
  seq_id = "pPri",
  feature_id = c("long_CDS", "med_CDS", "short_prom", "rbs"),
  start = c(100, 260, 140, 160),
  end = c(620, 560, 240, 195),
  strand = c("+", "+", "+", "+"),
  kind = c("Long CDS", "Medium CDS", "Promoter", "RBS")
)

ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = kind),
    data = feats, id = "feats", thickness = 3.4,
    position = position_lanes(
      side = "inside", order = "priority",
      priority = ~ end - start + 1, clearance = 2.0, lane_gap = 1.4
    )
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = feature_id),
    data = feats, layer = "feats", size = 3.1,
    label_layout = label_layout_repel(region = "outside", offset = 5)
  ) +
  scale_fill_manual(
    name = "Element",
    values = c("Long CDS" = "#2A837C", "Medium CDS" = "#4E8BA6", "Promoter" = "#D59B17", "RBS" = "#B54F39")
  ) +
  coord_circular(radius = 0.84, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
