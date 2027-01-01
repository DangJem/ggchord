library(ggchord)
library(dplyr)

# Detect primers and unique restriction cuts directly from pUC19 sequence
seq_df <- plasmid_example_pUC19
feats <- flagship_circular_example$references$pUC19$features |>
  filter(type != "primer_bind") |>
  mutate(feature_id = paste(label, start, end, sep = "/"))

primers <- find_primer_bindings(seq_df, circular = TRUE)
sites <- find_restriction_sites(seq_df, enzymes = c("EcoRI", "HindIII", "ScaI", "NdeI", "SspI"), circular = TRUE) |>
  filter_restriction_sites(cuts = 1)

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "double") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = feature_id, fill = type),
    data = feats, id = "features", thickness = 4.4, position = position_lanes(side = "inside")
  ) +
  scale_fill_plasmid() +
  geom_primer(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = primer_id),
    data = primers, id = "primers", position = position_offset(-8.5)
  ) +
  geom_primer_label(
    aes(feature_id = primer_id, label = name), data = primers, layer = "primers", size = 2.5,
    label_layout = label_layout_repel(region = "inside", fallback = "outside", side = "both", offset = 12, padding = 0.8, orientation = "horizontal")
  ) +
  geom_site(aes(seq_id = seq_id, pos = pos, feature_id = site_id), data = sites, id = "sites") +
  geom_site_label(
    aes(feature_id = site_id, label = enzyme), data = sites, layer = "sites", size = 2.7, leader = "elbow",
    label_layout = label_layout_repel(side = "positive", offset = 11, orientation = "horizontal")
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = label), data = feats, layer = "features", size = 2.8,
    label_layout = label_layout_repel(region = "on_feature", fallback = c("inside", "outside"), side = "both")
  ) +
  geom_seq_label_circle_center(aes(label = paste0(seq_id, "\n", length, " bp")), size = 3.2) +
  layout_annotations(preset = "circular_inside") +
  scale_seq_continuous(guide = "none") +
  coord_circular(fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
