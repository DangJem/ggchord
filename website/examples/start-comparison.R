library(ggplot2)
library(ggchord)
library(dplyr)

pair <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% pair)
first_hit <- ribbon_data_example |>
  filter(qaccver == pair[1], saccver == pair[2]) |>
  slice_head(n = 1)

comparison <- ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = first_hit) +
  geom_seq_label(
    label_layout = layout_label_fixed(orientation = "feature", side = "negative", offset = 8)
  ) +
  coord_chord()
comparison
