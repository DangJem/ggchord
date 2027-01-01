library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
genes <- data.frame(
  seq_id = c("A", "A", "B", "B"),
  feature_id = paste0("g", 1:4),
  start = c(16, 56, 20, 52),
  end = c(40, 82, 46, 76),
  strand = c("+", "-", "+", "-"),
  name = c("recA", "hypothetical", "dnaN", "parA")
)
key_labels <- genes[genes$name != "hypothetical", ]
left_labels <- transform(key_labels, instance_id = paste0("left:", seq_id))
right_labels <- transform(key_labels, instance_id = paste0("right:", seq_id))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, instance_id = instance_id, label = name),
    data = left_labels, layer = "genes", size = 3.0, hjust = 1, leader = "elbow",
    label_layout = label_layout_repel(arrangement = "local", orientation = "horizontal",
                               side = "negative", offset = 7, padding = 1.5)
  ) +
  geom_gene_label(
    aes(feature_id = feature_id, instance_id = instance_id, label = name),
    data = right_labels, layer = "genes", size = 3.0, hjust = 0, leader = "elbow",
    label_layout = label_layout_repel(arrangement = "local", orientation = "horizontal",
                               side = "positive", offset = 7, padding = 1.5)
  ) +
  geom_seq_label(aes(label = seq_id)) +
  scale_fill_strand(name = "Strand") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 46, fit = "labels", clip = "off")
