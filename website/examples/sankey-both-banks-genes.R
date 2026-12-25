library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(seq_id = "A", start = 18, end = 48, seq_id2 = "B", start2 = 20, end2 = 50)
genes <- data.frame(
  seq_id = c("A", "B"),
  start = c(20, 22), end = c(56, 58),
  strand = c("+", "-")
)
left_genes <- transform(genes, instance_id = paste0("left:", seq_id))
right_genes <- transform(genes, instance_id = paste0("right:", seq_id))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, avoid = "smooth", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_gene(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end, strand = strand, fill = strand),
    data = left_genes, id = "left_g", position = position_offset(-2.6)
  ) +
  geom_gene(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end, strand = strand, fill = strand),
    data = right_genes, id = "right_g", position = position_offset(2.6)
  ) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_strand(name = "Strand"), layers = c("left_g", "right_g")) +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 44, fit = "labels", clip = "off")
