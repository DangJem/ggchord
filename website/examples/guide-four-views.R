library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)
hit <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2]) |>
  slice_head(n = 1)
base <- ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hit)

ggchord_fusion(list(
  chord = base + coord_chord() + labs(title = "Chord"),
  rows = base + coord_collinear() + labs(title = "Collinear"),
  spokes = base + coord_radial_synteny(start_angle = 90, fit = "labels") + labs(title = "Radial synteny"),
  columns = base + coord_sankey() + labs(title = "Sankey")
)) +
  layout_fusion_grid(ncol = 2)
