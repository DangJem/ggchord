library(ggchord)
library(ggplot2)
library(dplyr)

query <- "MT108731.1"
subject <- "MT118296.1"
retained <- ribbon_data_example |>
  filter(qaccver == query, saccver == subject, length >= 1000)

ggchord(seq_data_example) +
  geom_alignment_segment(aes(colour = pident, linewidth = length), data = retained) +
  layout_dotplot(x_order = query, y_order = subject) +
  coord_dotplot()
