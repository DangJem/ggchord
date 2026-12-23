library(ggchord)

overview <- ggchord(data.frame(seq_id = "A", length = 100), aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  coord_circular()
detail <- ggchord(data.frame(seq_id = "B", length = 80), aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  coord_collinear(axis = "y")

ggchord_fusion(list(overview = overview, detail = detail)) +
  layout_fusion_grid(ncol = 2)
