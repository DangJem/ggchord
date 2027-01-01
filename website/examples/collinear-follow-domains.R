library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "Cluster", length = 120)
genes <- data.frame(
  seq_id = "Cluster",
  feature_id = c("g1", "g2", "g3"),
  start = c(10, 38, 74),
  end = c(46, 70, 108),
  strand = c("+", "-", "+")
)
domains <- data.frame(
  seq_id = "Cluster",
  feature_id = c("g1", "g2", "g3"),
  start = c(16, 44, 84),
  end = c(32, 60, 100),
  kind = c("ATPase", "HTH", "Catalytic")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = feature_id),
    data = genes, id = "genes", fill = "#DDE7EB", colour = "grey35",
    position = position_lanes_strand(clearance = 2, lane_gap = 1.5)
  ) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, feature_id = feature_id, fill = kind),
    data = domains, shape = "block", thickness = 2.6,
    position = position_follow(layer = "genes", by = "feature_id")
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "negative", offset = 10)) +
  scale_fill_manual(name = "Domain", values = c(ATPase = "#2A837C", HTH = "#D59B17", Catalytic = "#B54F39")) +
  coord_collinear(fit = "labels", clip = "off")
