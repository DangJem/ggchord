library(ggchord)
library(ggplot2)

overview <- ggchord(data.frame(accver = "A", length = 100)) +
  geom_seq() +
  coord_circular()
detail <- ggchord(data.frame(accver = "B", length = 80)) +
  geom_seq_arrow() +
  coord_collinear(axis = "y")

hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

ggchord_fusion(list(overview = overview, detail = detail)) +
  layout_fusion_grid(ncol = 2) +
  geom_link_ribbon(aes(qpanel_path = "overview", spanel_path = "detail"), data = hit)
