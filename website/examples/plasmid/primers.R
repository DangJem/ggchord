# @section primer-layer
primers <- reference$primers |>
  mutate(label = paste0(label, " (", start, "–", end, ")"))
map <- map +
  geom_primer(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = primers, id = "primers", shape = shape_spec("arrow", head_length = 0.8),
    fill = "#7852A2", colour = "#7852A2", thickness = 0.76) +
  geom_primer_label(aes(label = label), layer = "primers", size = 3, fontface = "bold",
    colour = "#7852A2", segment_colour = "#8D65BB", segment_linewidth = 0.26,
    label_layout = label_layout_repel(region = "outside", orientation = "horizontal",
      offset = 2.7, fit = "none"))
