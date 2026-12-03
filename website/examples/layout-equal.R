library(ggchord)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)
hit <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2]) |>
  slice_head(n = 1)

ggchord(reference) +
  layout_sequences(length_mode = "equal") +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  scale_seq_continuous(breaks = list(
    "MT108731.1" = c(1, 20000, 40000, 64323),
    "MT118296.1" = c(1, 10000, 20000, 32090)
  )) +
  coord_collinear()
