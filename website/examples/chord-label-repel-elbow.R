library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "R", length = 120)
genes <- data.frame(
  feature_id = paste0("g", 1:5),
  seq_id = "R",
  start = c(12, 20, 28, 36, 44),
  end = c(19, 27, 35, 43, 51),
  strand = c("+", "+", "-", "+", "+"),
  label = c("Tail fiber protein", "Capsid scaffold", "Portal protein", "Terminase large", "DNA helicase")
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  scale_fill_strand(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels", clip = "off")

ggchord_fusion(list(
  fixed = base + geom_gene_label(
    aes(feature_id = feature_id, label = label),
    data = genes, layer = "genes", size = 2.8,
    label_layout = label_layout_fixed(orientation = "horizontal", side = "positive", offset = 5)
  ) + labs(title = "label_layout_fixed() (overlap)"),
  repel = base + geom_gene_label(
    aes(feature_id = feature_id, label = label),
    data = genes, layer = "genes", size = 2.8,
    leader = "elbow",
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 10, padding = 1.6,
      fit = "wrap", wrap = 14, max_lines = 2
    )
  ) + labs(title = 'label_layout_repel(leader = "elbow")')
)) +
  layout_fusion_grid(ncol = 2)
