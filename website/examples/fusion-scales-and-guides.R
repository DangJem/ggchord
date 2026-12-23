library(ggchord)
library(tibble)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))

backbones <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), id = "backbone")
arc <- backbones + coord_chord()
rows <- backbones + coord_collinear()
members <- tibble(panel_path = list("arc", "rows"), layer_id = "backbone")

# @step targets data data.frame(panel = unlist(members$panel_path), layer = members$layer_id)
ggchord_fusion(list(arc = arc, rows = rows), guides = "collect") +
  layout_fusion_grid(ncol = 2, widths = c(1, 1.4), gap = 4) +
  scale_for(scale_colour_sequence(), layers = members)
