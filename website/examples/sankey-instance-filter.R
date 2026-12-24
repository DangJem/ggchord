library(ggchord)
library(ggplot2)

# Place genes only on the left bank and sequence labels only on the right bank
seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
links <- data.frame(seq_id = "A", start = 20, end = 45, seq_id2 = "B", start2 = 25, end2 = 50)
left_genes <- data.frame(
  seq_id = c("A", "B"), instance_id = c("left:A", "left:B"),
  start = c(55, 10), end = c(80, 22), strand = c("+", "-")
)
right_labels <- data.frame(seq_id = c("A", "B"), instance_id = c("right:A", "right:B"))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2), data = links, alpha = 0.5) +
  geom_seq(aes(colour = seq_id), linewidth = 1.4) +
  geom_gene(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end, strand = strand),
    data = left_genes, position = position_offset(-2.5)
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = seq_id),
    data = right_labels, hjust = 0
  ) +
  scale_seq_continuous(guide = "none") +
  coord_sankey(column_gap = 42, fit = "labels")
