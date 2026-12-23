library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)
features <- data.frame(
  seq_id = "R", start = c(10, 40, 70), end = c(25, 55, 85),
  type = c("gene", "repeat", "gene")
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end),
    data = features, fill = "#2B7580", position = position_offset(-4)
  ) +
  coord_circular()
