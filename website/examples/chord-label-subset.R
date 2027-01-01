library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(120, 90))
genes <- data.frame(
  feature_id = c("g1", "g2", "g3", "g4"),
  seq_id = c("A", "A", "A", "B"),
  start = c(15, 42, 70, 20),
  end = c(36, 62, 95, 50),
  strand = c("+", "-", "+", "-"),
  label = c("recA", "hypothetical", "dnaN", "parA")
)
key_labels <- genes[genes$feature_id %in% c("g1", "g3", "g4"), ]

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, label = label),
    data = key_labels, layer = "genes",
    label_layout = label_layout_repel(side = "positive", offset = 8)
  ) +
  scale_fill_strand() +
  coord_chord(fit = "labels")
