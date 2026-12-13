library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
genes <- data.frame(seq_id = "R", start = c(12, 32), end = c(40, 55),
                    strand = c("+", "-"))

ggchord(reference) +
  geom_seq() +
  geom_gene(
    data = genes, position = position_feature_avoid_overlap(side = "negative")
  ) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
