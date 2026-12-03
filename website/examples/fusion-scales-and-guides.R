library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)

make_view <- function(coordinates) {
  ggchord(reference) +
    geom_seq(aes(colour = accver), id = "backbone") +
    scale_seq_continuous(name = NULL, breaks = c(10000, 30000)) +
    coordinates
}
arc <- make_view(coord_chord(fit = "labels"))
rows <- make_view(coord_collinear())
members <- tibble(panel_path = list("arc", "rows"), layer_id = "backbone")

ggchord_fusion(list(arc = arc, rows = rows), guides = "collect") +
  layout_fusion_grid(ncol = 2, widths = c(1, 1.4), gap = 4) +
  scale_for(scale_colour_sequence(), layers = members)
