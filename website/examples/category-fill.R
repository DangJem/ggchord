library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "R", length = 100)
features <- data.frame(
  accver = "R", start = c(10, 40, 70), end = c(25, 55, 85),
  type = c("gene", "repeat", "gene")
)

ggchord(reference) +
  geom_seq() +
  geom_feature(aes(fill = type), data = features, position = position_feature_offset(-4)) +
  scale_fill_manual(values = c(gene = "#2B7580", "repeat" = "#C5753B")) +
  coord_circular()
