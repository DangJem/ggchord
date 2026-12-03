library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "R", length = 100)
plus <- data.frame(accver = "R", start = 15, end = 30, strand = "+", offset_mm = 5)
minus <- data.frame(accver = "R", start = 55, end = 75, strand = "-", offset_mm = -9)

ggchord(reference) +
  geom_seq() +
  geom_gene(aes(position_offset = offset_mm), data = plus,
            position = position_feature_offset(), thickness = 2) +
  geom_gene(aes(position_offset = offset_mm), data = minus,
            position = position_feature_offset(), thickness = 5) +
  coord_circular()
