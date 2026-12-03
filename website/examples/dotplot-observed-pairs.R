library(ggchord)

comparison <- flagship_dotplot_example
ggchord(comparison$seq_data) +
  geom_alignment_segment(data = comparison$links) +
  layout_dotplot(x_gap = 4000, y_gap = 4000) +
  coord_dotplot()
