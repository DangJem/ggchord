library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  seq_id = c("A", "B", "A"), start = c(60, 12, 65), end = c(75, 20, 80),
  strand = c("+", "-", "-")
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes,
    position = position_lanes_strand()
  ) +
  scale_fill_strand() +
  geom_seq_label(aes(label = seq_id)) +
  coord_chord()
