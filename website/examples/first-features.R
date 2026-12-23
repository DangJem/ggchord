library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)
genes <- data.frame(
  seq_id = c("A", "B"), start = c(60, 12), end = c(75, 20), strand = c("+", "-")
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit
  ) +
  geom_seq_label(aes(label = seq_id)) +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
  coord_chord()
