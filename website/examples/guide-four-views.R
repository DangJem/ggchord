library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

base <- ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit)

ggchord_fusion(list(
  chord = base + coord_chord() + labs(title = "Chord"),
  rows = base + coord_collinear() + labs(title = "Collinear"),
  spokes = base + coord_radial_synteny(start_angle = 90, fit = "labels") + labs(title = "Radial synteny"),
  columns = base + coord_sankey() + labs(title = "Sankey")
)) +
  layout_fusion_grid(ncol = 2)
