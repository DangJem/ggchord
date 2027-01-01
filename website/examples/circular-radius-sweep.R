library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pVec", length = 1000) |> as_ggchord_seq(topology = "circular")
feats <- data.frame(seq_id = "pVec", start = c(120, 480, 760), end = c(340, 680, 920),
                    strand = c("+", "-", "+"), name = c("ori", "ampR", "lacZ"))

base <- ggchord(seq_df) +
  geom_seq(linewidth = 1.2, colour = "grey30") +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = name),
               data = feats, id = "f", position = position_offset(-2.6)) +
  geom_feature_label(aes(label = name), data = feats, layer = "f",
                     label_layout = label_layout_repel(region = "outside", offset = 5)) +
  scale_fill_manual(guide = "none", values = c(ori = "#D59B17", ampR = "#B54F39", lacZ = "#2A837C")) +
  scale_seq_continuous(guide = "none") +
  theme_ggchord_plasmid()

ggchord_fusion(list(
  r55 = base + coord_circular(radius = 0.55, fit = "labels") + labs(title = "radius = 0.55"),
  r78 = base + coord_circular(radius = 0.78, fit = "labels") + labs(title = "radius = 0.78"),
  r98 = base + coord_circular(radius = 0.98, fit = "labels") + labs(title = "radius = 0.98")
)) +
  layout_fusion_grid(ncol = 3)
