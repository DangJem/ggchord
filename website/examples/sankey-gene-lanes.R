library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
genes <- data.frame(
  seq_id = c("A", "A", "A", "B", "B"),
  start = c(12, 30, 62, 18, 48),
  end = c(38, 56, 86, 46, 78),
  strand = c("+", "-", "+", "+", "-")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)
  ) +
  geom_seq_label(aes(label = seq_id)) +
  scale_fill_strand(name = "Strand") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 42, fit = "labels", clip = "off")
