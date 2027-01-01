library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pRep", length = 1000) |> as_ggchord_seq(topology = "circular")
sites <- data.frame(
  seq_id = "pRep",
  feature_id = paste0("e", 1:4),
  start = c(120, 145, 520, 810),
  end = c(140, 165, 540, 830),
  strand = "+",
  label = c("EcoRI", "EcoRI", "BamHI", "HindIII")
)

ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = label),
    data = sites, id = "sites", thickness = 3.2,
    position = position_offset(-2.8)
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = label),
    data = sites, layer = "sites", repeats = "collect", size = 3.2,
    label_layout = label_layout_repel(region = "outside", offset = 5)
  ) +
  scale_fill_manual(guide = "none", values = c(EcoRI = "#B54F39", BamHI = "#2A837C", HindIII = "#4E8BA6")) +
  coord_circular(radius = 0.84, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
