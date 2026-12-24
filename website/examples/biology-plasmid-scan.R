library(ggchord)
library(ggplot2)
library(dplyr)

# Build a circular plasmid map directly from built-in sequence search helpers
seq_df <- plasmid_example_pUC19
feats <- flagship_circular_example$references$pUC19$features |>
  filter(type != "primer_bind") |>
  mutate(feature_id = paste(label, start, end, sep = "/"))

primers <- find_primer_bindings(seq_df, circular = TRUE)

sites <- find_restriction_sites(
  seq_df,
  enzymes = c("EcoRI", "HindIII", "ScaI", "NdeI", "SspI", "AlwNI", "BspHI", "PvuI"),
  circular = TRUE
) |>
  filter_restriction_sites(cuts = 1)

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "double", thickness = 1.4, linewidth = 0.5, colour = "#24363A") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = type),
    data = feats, id = "features", thickness = 4.6, colour = "#2C3538", linewidth = 0.28,
    position = position_lanes(side = "inside", clearance = 0.5)
  ) +
  scale_fill_plasmid(name = "Element") +
  geom_primer(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = primer_id),
    data = primers, id = "primers", colour = "#7D3C98", linewidth = 0.7,
    position = position_offset(-8.5)
  ) +
  geom_primer_label(
    aes(feature_id = primer_id, label = name),
    data = primers, layer = "primers", size = 2.7, colour = "#5B2C6F",
    label_layout = label_repel(side = "negative", offset = 12, orientation = "horizontal")
  ) +
  geom_site(
    aes(seq_id = seq_id, pos = pos, feature_id = site_id),
    data = sites, id = "sites", colour = "#B84738", size = 1.8
  ) +
  geom_site_label(
    aes(feature_id = site_id, label = enzyme),
    data = sites, layer = "sites", size = 2.8, colour = "#24363A",
    leader = "elbow", segment_colour = "#6B7472", segment_linewidth = 0.22,
    label_layout = label_repel(side = "positive", offset = 11, orientation = "horizontal")
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = label),
    data = feats, layer = "features", size = 2.9, fontface = "bold",
    label_layout = label_repel(region = "on_feature", fallback = c("inside", "outside"), side = "both")
  ) +
  geom_seq_label_circle_center(
    aes(label = paste0(seq_id, "\n", scales::comma(length), " bp")),
    size = 3.5, fontface = "bold", colour = "#24363A"
  ) +
  layout_annotations(preset = "circular_inside") +
  scale_seq_continuous(guide = "none") +
  coord_circular(fit = "labels", clip = "off") +
  theme_ggchord_plasmid() +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )
