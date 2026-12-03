library(ggplot2)
library(ggchord)
library(dplyr)

comparison <- flagship_dotplot_example
order <- comparison$seq_data$accver
ggchord(comparison$seq_data) +
  geom_alignment_segment(aes(colour = pident), data = comparison$links, linewidth = 0.8) +
  scale_colour_link_pident(breaks = c(0, 50, 100)) +
  layout_dotplot(x_order = order, y_order = order, x_gap = 4000, y_gap = 4000) +
  coord_dotplot() +
  theme(legend.position = "bottom")
