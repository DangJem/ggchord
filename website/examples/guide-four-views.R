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
  geom_seq(aes(colour = accver), show.legend = FALSE) +
  scale_colour_manual(values = c("MT108731.1" = "#0072B2", "MT118296.1" = "#D55E00")) +
  scale_seq_continuous(name = NULL, breaks = c(10000, 30000)) +
  geom_link_ribbon(data = hit, fill = "#76B3A5", alpha = 0.8) +
  theme_ggchord_minimal() +
  theme(plot.margin = margin(6, 18, 10, 18))

ggchord_fusion(list(
  chord = base + coord_chord(fit = "labels") + labs(title = "Chord"),
  rows = base + coord_collinear() + labs(title = "Collinear"),
  spokes = base + coord_radial_synteny(start_angle = 80, fit = "labels") + labs(title = "Radial synteny"),
  columns = base + coord_sankey(fit = "labels") + labs(title = "Sankey")
)) +
  layout_fusion_grid(ncol = 2, gap = 5)
