library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "Operon", length = 80)
genes <- data.frame(
  seq_id = "Operon",
  feature_id = paste0("g", 1:5),
  start = c(10, 20, 30, 40, 50),
  end = c(18, 28, 38, 48, 58),
  strand = c("+", "+", "-", "+", "+"),
  product = c("Tail fiber protein", "Capsid scaffold", "Portal protein", "Terminase large", "DNA helicase")
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  scale_fill_strand(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")

ggchord_fusion(list(
  fixed = base + geom_gene_label(
    aes(feature_id = feature_id, label = product),
    data = genes, layer = "genes", size = 2.9,
    label_layout = label_layout_fixed(side = "positive", offset = 4)
  ) + labs(title = "label_layout_fixed() (overlap)"),
  repel = base + geom_gene_label(
    aes(feature_id = feature_id, label = product),
    data = genes, layer = "genes", size = 2.9, leader = "elbow",
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 8, padding = 1.6,
      fit = "wrap", wrap = 14, max_lines = 2
    )
  ) + labs(title = 'label_layout_repel(leader = "elbow")')
)) +
  layout_fusion_grid(ncol = 1)
