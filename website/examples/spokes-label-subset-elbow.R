library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 85, 80))
genes <- data.frame(
  seq_id = c("A", "A", "B", "B", "C"),
  feature_id = paste0("g", 1:5),
  start = c(15, 55, 18, 52, 24),
  end = c(40, 82, 44, 76, 62),
  strand = c("+", "-", "+", "-", "+"),
  name = c("recA", "hypothetical", "dnaN", "hypothetical", "parA")
)
key_labels <- genes[genes$name != "hypothetical", ]

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, label = name),
    data = key_labels, layer = "genes", size = 3.0, leader = "elbow",
    label_layout = label_layout_repel(
      arrangement = "local", orientation = "horizontal",
      side = "positive", offset = 8, padding = 1.8
    )
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_fill_strand(name = "Strand") +
  coord_spokes(inner_radius = 0.25, fit = "labels", clip = "off")
