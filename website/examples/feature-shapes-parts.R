library(ggchord)
library(ggplot2)
library(dplyr)

# Showcase built-in feature shapes, multi-part shape_part() styling, and highlighted backbone regions
seq_df <- data.frame(
  seq_id = c("Arrow presets", "Geometric presets", "Multi-part styling"),
  length = c(1000, 1000, 1000),
  stringsAsFactors = FALSE
)

regions <- data.frame(
  seq_id = c("Arrow presets", "Multi-part styling"),
  start = c(80, 140),
  end = c(920, 860),
  stringsAsFactors = FALSE
)

arrow_df <- data.frame(
  seq_id = "Arrow presets",
  start = c(100, 380, 680),
  end = c(320, 610, 900),
  strand = c("+", "+", "-"),
  preset = c("arrow_flush", "arrow_block", "chevron"),
  stringsAsFactors = FALSE
)

geom_df <- data.frame(
  seq_id = "Geometric presets",
  start = c(100, 360, 640),
  end = c(300, 560, 880),
  strand = c(".", "+", "."),
  preset = c("block", "triangle", "diamond"),
  stringsAsFactors = FALSE
)

multipart_df <- data.frame(
  seq_id = "Multi-part styling",
  start = c(180, 540),
  end = c(460, 820),
  strand = c("+", "-"),
  label = c("Two-tone gene", "Highlighted tip"),
  stringsAsFactors = FALSE
)

two_tone <- shape_spec(
  "arrow_block",
  head = shape_part(length = 4.5, width = 1.25, fill = "#C84B3B", colour = "#24363A"),
  body = shape_part(fill = "#E8C58E", colour = "#24363A")
)

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end),
    data = regions, thickness = 7.5, fill = "#E8F2EE", colour = NA, alpha = 0.85,
    inherit.aes = FALSE
  ) +
  geom_seq(shape = "band", thickness = 1.3, fill = "#24363A", colour = NA) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, shape = preset),
    data = arrow_df, thickness = 4.2, fill = "#29867A", colour = "#24363A", linewidth = 0.35
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, shape = preset),
    data = geom_df, thickness = 4.2, fill = "#4F5D8A", colour = "#24363A", linewidth = 0.35
  ) +
  scale_shape_identity() +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = multipart_df, shape = two_tone, thickness = 4.6, linewidth = 0.35
  ) +
  geom_seq_label(
    aes(label = seq_id), anchor = "start", hjust = 1, size = 3.0, fontface = "bold",
    label_layout = label_fixed(orientation = "horizontal", offset_along = -2.0, offset = 0)
  ) +
  scale_seq_continuous("Position (bp)") +
  coord_collinear(row_gap = 18, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank()
  )
