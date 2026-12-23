library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
genes <- data.frame(seq_id = "R", start = c(15, 55), end = c(30, 75),
                   strand = c("+", "-"), offset_mm = c(5, -9))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, position_offset = offset_mm),
    data = genes,
    position = position_offset(), thickness = c("+" = 2, "-" = 5)
  ) +
  coord_circular()
