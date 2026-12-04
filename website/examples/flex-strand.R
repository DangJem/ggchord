library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "R", length = 100)
genes <- data.frame(accver = "R", start = c(15, 55), end = c(30, 75),
                   strand = c("+", "-"), offset_mm = c(5, -9))

ggchord(reference) +
  geom_seq() +
  geom_gene(aes(position_offset = offset_mm), data = genes,
            position = position_feature_offset(), thickness = c("+" = 2, "-" = 5)) +
  coord_circular()
