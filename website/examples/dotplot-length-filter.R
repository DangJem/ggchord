library(ggplot2)
library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)

hits <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2])

retained <- hits |>
  filter(length >= 1000)
ggchord(reference) +
  geom_alignment_segment(aes(colour = pident, linewidth = length), data = retained) +
  scale_colour_link_pident(breaks = c(0, 50, 100)) +
  scale_linewidth_continuous(name = "Alignment columns", range = c(0.7, 1.8)) +
  layout_dotplot(x_order = ids[1], y_order = ids[2]) +
  coord_dotplot() +
  theme(legend.position = "bottom", plot.margin = margin(8, 22, 8, 8))
