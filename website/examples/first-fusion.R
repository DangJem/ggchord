library(ggchord)

overview <- ggchord(data.frame(seq_id = "A", length = 100)) +
  geom_seq() +
  coord_circular()
detail <- ggchord(data.frame(seq_id = "B", length = 80)) +
  geom_seq_arrow() +
  coord_collinear(axis = "y")

hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

ggchord_fusion(list(overview = overview, detail = detail)) +
  layout_fusion_grid(ncol = 2) +
  geom_link_ribbon(aes(panel_path = "overview", panel_path2 = "detail"), data = hit)
