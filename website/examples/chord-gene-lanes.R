library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  accver = c("A", "B", "A"), start = c(60, 12, 65), end = c(75, 20, 80),
  strand = c("+", "-", "-")
)

ggchord(reference) +
  geom_seq_arrow() +
  geom_gene(
    aes(fill = strand), data = genes,
    position = position_feature_by_strand()
  ) +
  scale_fill_strand() +
  geom_seq_label() +
  coord_chord()
