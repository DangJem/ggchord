# @section feature-layer
map <- ggchord(reference$seq_data) +
  geom_seq(geometry = "double", thickness = 1.4, linewidth = 0.52, colour = "#292826") +
  geom_feature(
    aes(fill = feature_color, shape = feature_shape, position_priority = span),
    data = features, id = "annotations", thickness = 5.3, linewidth = 0.32,
    position = position_plasmid_inside(clearance = 0.6, order = "priority"),
    colour = "#393635", segment_boundaries = TRUE
  ) +
  scale_fill_identity() +
  scale_shape_identity()

# @section labels
map <- map +
  geom_seq_label_center(aes(label = paste0(accver, "\n", scales::comma(length), " bp")),
    size = 3.55, fontface = "bold") +
  scale_seq_continuous(name = NULL, labels = scales::label_comma(),
    guide = guide_seq_axis(side = "negative")) +
  layout_annotations(scenario = "plasmid") +
  coord_circular(fit = "labels", clip = "off") +
  theme_ggchord_plasmid() +
  geom_feature_label(aes(label = label, fill = feature_color), anchor_layer = "annotations",
    repeats = "collect", size = 3, outer_size = 3.3,
    segment_colour = "#77736E", segment_linewidth = 0.20,
    label_layout = layout_label_repel(region = "on_feature",
      fallback = c("inside", "outside"), side = "both", offset = 0))
