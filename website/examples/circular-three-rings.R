library(ggchord)
library(ggplot2)
library(dplyr)

# Arrange three related plasmids on three concentric rings with per-ring alignments and a center title
p_names <- c("pETDuet-1", "pBR322", "pUC19")
ring_tbl <- bind_rows(lapply(seq_along(p_names), function(i) {
  ref <- flagship_circular_example$references[[p_names[i]]]
  data.frame(
    seq_id = p_names[i],
    length = ref$seq_data$length[1],
    tier = c("Outer", "Middle", "Inner")[i],
    stringsAsFactors = FALSE
  )
}))

feats <- bind_rows(lapply(p_names, function(nm) {
  flagship_circular_example$references[[nm]]$features |>
    filter(label %in% c("AmpR", "ori", "f1 ori", "rop", "lacI", "lacZα", "TcR")) |>
    select(seq_id, start, end, strand, label, type)
}))

# Shared AmpR and ori cassettes between adjacent plasmid tiers
links <- data.frame(
  seq_id = c("pUC19", "pUC19", "pBR322", "pBR322"),
  start = c(867, 1626, 2534, 3293),
  end = c(1455, 2486, 3122, 4153),
  seq_id2 = c("pBR322", "pBR322", "pETDuet-1", "pETDuet-1"),
  start2 = c(2534, 3293, 2150, 1116),
  end2 = c(3122, 4153, 2738, 1976),
  strand = c("+", "+", "+", "+"),
  strand2 = c("+", "+", "-", "+"),
  cassette = c("ori", "AmpR", "ori (inverted)", "AmpR"),
  stringsAsFactors = FALSE
)

ggchord(ring_tbl, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "tier", order = c("Outer", "Middle", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.00, start_angle = 90) +
  layout_ring(id = "Middle", radius = 0.68, start_angle = 90) +
  layout_ring(id = "Inner", radius = 0.38, start_angle = 90) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = cassette
    ),
    data = links, route = "radial", curvature = 0.1,
    alpha = 0.48, colour = "#3B4A4F", linewidth = 0.16, id = "ribbons"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Shared cassette",
      values = c("AmpR" = "#D6893B", "ori" = "#2A847A", "ori (inverted)" = "#356579")
    ),
    layers = "ribbons"
  ) +
  geom_seq(shape = "band", thickness = 1.8, fill = "#2F4852", colour = NA) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = type),
    data = feats, shape = shape_spec("arrow_flush", head_length = 1.4),
    thickness = 2.6, colour = "#2C3538", linewidth = 0.2,
    position = position_lanes(side = "outside", clearance = 0.4), id = "feats"
  ) +
  scale_for(
    scale_fill_manual(
      name = "Feature type",
      values = c("CDS" = "#B84738", "rep_origin" = "#E2A93B")
    ),
    layers = "feats"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    size = 2.9, fontface = "bold",
    label_layout = label_fixed(side = "negative", offset = 3.2, orientation = "tangent")
  ) +
  geom_seq_label_circle_center(
    aes(label = "3-ring\nplasmid series"),
    data = filter(ring_tbl, seq_id == "pUC19"),
    size = 3.0, fontface = "bold", colour = "#24363A"
  ) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
