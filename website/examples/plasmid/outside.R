# @section outside-label
map <- map +
  geom_feature_label(aes(label = outer_label, fill = feature_color), anchor_layer = "annotations",
    repeats = "collect", size = 3.3, fontface = "bold",
    segment_colour = "#77736E", segment_linewidth = 0.20,
    label_layout = layout_label_repel(region = "outside", orientation = "horizontal",
      offset = 2.6, fit = "none"))
