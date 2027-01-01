library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
genes <- data.frame(
  seq_id = c("A", "A", "A", "B", "B"),
  feature_id = c("g1", "g2", "g3", "g4", "g5"),
  start = c(10, 38, 68, 18, 52),
  end = c(30, 58, 88, 42, 76),
  strand = c("+", "-", "+", "+", "-"),
  name = c("recA", "hypothetical", "parA", "dnaN", "hypothetical")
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
    data = key_labels, layer = "genes", size = 3.2,
    label_layout = label_layout_fixed(side = "positive", offset = 4)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_fill_strand() +
  layout_sequences(gap = 18) +
  coord_collinear(fit = "labels", clip = "off")
