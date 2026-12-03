library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)
hits <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2])

ggchord(reference) +
  layout_sequences(order = rev(ids), orientation = c("MT108731.1" = -1, "MT118296.1" = 1)) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hits) +
  geom_seq_label() +
  coord_collinear()
