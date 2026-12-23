library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
genes <- data.frame(seq_id = "R", start = c(12, 32), end = c(40, 55),
                    strand = c("+", "-"))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = genes, position = position_lanes(side = "negative")
  ) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
