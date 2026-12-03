library(ggchord)
library(dplyr)

reference <- seq_data_example |>
  filter(accver %in% c("MT108731.1", "MT118296.1"))

ggchord(reference) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(
    side = "negative", offset = c("MT108731.1" = 18)
  )) +
  coord_chord()
