library(ggchord)
library(dplyr)

query <- "MT108731.1"
subject <- "MT118296.1"
hit <- ribbon_data_example |>
  filter(qaccver == query, saccver == subject) |>
  slice_head(n = 1)

ggchord(seq_data_example) +
  geom_alignment_segment(data = hit) +
  layout_dotplot(x_order = query, y_order = subject, y_orientation = -1) +
  coord_dotplot(expand = TRUE)
