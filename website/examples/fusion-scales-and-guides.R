library(ggchord)
library(ggplot2)
library(tibble)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))

backbones <- ggchord(reference) +
  geom_seq_arrow(aes(colour = accver), id = "backbone")
arc <- backbones + coord_chord()
rows <- backbones + coord_collinear()
members <- tibble(panel_path = list("arc", "rows"), layer_id = "backbone")

ggchord_fusion(list(arc = arc, rows = rows), guides = "collect") +
  layout_fusion_grid(ncol = 2, widths = c(1, 1.4), gap = 4) +
  scale_for(scale_colour_sequence(), layers = members)
