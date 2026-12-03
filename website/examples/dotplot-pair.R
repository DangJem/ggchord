library(ggchord)
library(dplyr)

query <- "MT108731.1"
subject <- "MT118296.1"
hits <- ribbon_data_example |>
  filter(qaccver == query, saccver == subject)

ggchord(seq_data_example) +
  geom_alignment_segment(data = hits) +
  layout_dotplot(x_order = query, y_order = subject) +
  coord_dotplot(expand = TRUE)
