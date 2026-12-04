library(ggchord)

overview <- ggchord(data.frame(accver = "A", length = 100)) +
  geom_seq() +
  coord_circular()
detail <- ggchord(data.frame(accver = "B", length = 80)) +
  geom_seq_arrow() +
  coord_collinear(axis = "y")

ggchord_fusion(list(overview = overview, detail = detail)) +
  layout_fusion_grid(ncol = 2)
