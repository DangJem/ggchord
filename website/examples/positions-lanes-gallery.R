library(ggchord)
library(ggplot2)
library(dplyr)

# Compare reading-frame, transcript, grouped, manual, and follower lane positioning
seq_df <- data.frame(
  seq_id = c("Frames", "Transcripts", "Grouped", "Manual"),
  length = c(1200, 1200, 1200, 1200),
  stringsAsFactors = FALSE
)

frame_feats <- data.frame(
  seq_id = "Frames",
  start = c(100, 260, 420, 180, 620, 760),
  end = c(340, 520, 680, 460, 940, 1080),
  strand = c("+", "+", "+", "-", "-", "-"),
  frame = c(1L, 2L, 3L, -1L, -2L, -3L),
  label = c("ORF+1", "ORF+2", "ORF+3", "ORF-1", "ORF-2", "ORF-3"),
  stringsAsFactors = FALSE
)

tx_feats <- data.frame(
  seq_id = "Transcripts",
  transcript_id = c("isoA", "isoA", "isoA", "isoB", "isoB"),
  start = c(120, 420, 820, 180, 720),
  end = c(300, 620, 1040, 520, 1060),
  strand = "+",
  stringsAsFactors = FALSE
)

grp_feats <- data.frame(
  seq_id = "Grouped",
  start = c(120, 320, 220, 640, 780),
  end = c(380, 600, 540, 940, 1100),
  strand = "+",
  cls = c("Core", "Core", "Accessory", "Core", "Accessory"),
  stringsAsFactors = FALSE
)

man_feats <- data.frame(
  seq_id = "Manual",
  start = c(150, 450, 750),
  end = c(380, 700, 1020),
  strand = "+",
  lane = c(1, 2, 1),
  feature_id = c("m1", "m2", "m3"),
  stringsAsFactors = FALSE
)

follow_feats <- data.frame(
  seq_id = "Manual",
  start = c(210, 520, 830),
  end = c(310, 630, 940),
  strand = "+",
  feature_id = c("m1", "m2", "m3"),
  stringsAsFactors = FALSE
)

spread_sites <- data.frame(
  seq_id = "Manual",
  pos = c(240, 260, 280),
  stringsAsFactors = FALSE
)

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", thickness = 1.4, fill = "#24363A", colour = NA) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, position_frame = frame),
    data = frame_feats, thickness = 2.0, fill = "#29867A", colour = "#24363A", linewidth = 0.2,
    position = position_lanes_frame(clearance = 0.6, lane_pitch = 2.8)
  ) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, position_unit = transcript_id),
    data = tx_feats, thickness = 2.2, fill = "#4F5D8A", colour = "#24363A", linewidth = 0.2,
    position = position_lanes_transcript(side = "positive", clearance = 0.8)
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        position_group = cls, fill = cls),
    data = grp_feats, thickness = 2.2, colour = "#24363A", linewidth = 0.2,
    position = position_lanes_group(levels = c("Core", "Accessory"), side = "positive", clearance = 0.8),
    id = "grp_layer"
  ) +
  scale_for(
    scale_fill_manual(name = "Group lane", values = c("Core" = "#C84B3B", "Accessory" = "#E2A93B")),
    layers = "grp_layer"
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        position_lane = lane, feature_id = feature_id),
    data = man_feats, thickness = 2.4, fill = "#356579", colour = "#24363A", linewidth = 0.2,
    position = position_lanes_manual(side = "positive", lane_pitch = 3.4),
    id = "manual_layer"
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = feature_id),
    data = follow_feats, thickness = 1.6, fill = "#C84B3B", colour = NA,
    position = position_follow(layer = "manual_layer", by = "feature_id", offset = 1.6)
  ) +
  geom_site(
    aes(seq_id = seq_id, pos = pos),
    data = spread_sites, colour = "#8C5828", size = 1.8,
    position = position_spread(side = "negative", max_displacement = 14, padding = 1.0)
  ) +
  geom_labels(
    aes(seq_id = seq_id, label = seq_id),
    geom = "seq", anchor = "start", hjust = 1, size = 3.0, fontface = "bold",
    label_layout = label_fixed(orientation = "horizontal", offset_along = -2.0, offset = 0)
  ) +
  scale_seq_continuous("Position (bp)") +
  coord_collinear(row_gap = 20, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )
