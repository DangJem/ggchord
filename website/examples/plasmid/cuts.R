# @section site-labels
cut_labels <- reference$sites |>
  mutate(boundary = coalesce(cut_top, cut_bottom)) |>
  filter(!is.na(boundary)) |>
  group_by(accver, boundary) |>
  summarise(enzyme_label = paste(unique(enzyme), collapse = " – "),
    source_members = list(site_id), site_id = first(site_id), .groups = "drop") |>
  mutate(coordinate_label = paste0("(", boundary, ")"), label = paste(enzyme_label, coordinate_label))

# @section cut-layers
map <- map +
  geom_restriction_site(data = reference$sites, id = "cuts", size = 1, colour = "#383535") +
  geom_site_label(aes(label = label), data = cut_labels, anchor_layer = "cuts", size = 3,
    colour = "#383535", segment_colour = "#8A8177", segment_linewidth = 0.19,
    label_layout = layout_label_repel(region = "outside", orientation = "horizontal",
      offset = 2.6, fit = "none"))
