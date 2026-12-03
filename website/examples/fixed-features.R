library(ggchord)

reference <- data.frame(accver = "R", length = 100)
features <- data.frame(
  accver = "R", start = c(10, 40, 70), end = c(25, 55, 85),
  type = c("gene", "repeat", "gene")
)

ggchord(reference) +
  geom_seq() +
  geom_feature(data = features, fill = "#2B7580", position = position_feature_offset(-4)) +
  coord_circular()
