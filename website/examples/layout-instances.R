library(ggchord)
library(ggplot2)
library(dplyr)

ids <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% ids)
windows <- tibble(
  instance_id = c("top", "middle", "bottom"),
  accver = c(ids[1], ids[2], ids[1])
) |>
  left_join(reference, by = "accver") |>
  transmute(instance_id, accver, start = 1L, end = length)

hits <- ribbon_data_example |>
  filter(qaccver == ids[1], saccver == ids[2]) |>
  mutate(qinstance = c("top", "bottom", "bottom"), sinstance = "middle")

ggchord(reference) +
  layout_sequences(order = windows$instance_id, windows = windows) +
  geom_seq() +
  geom_link_ribbon(data = hits) +
  geom_seq_label(aes(label = accver)) +
  coord_collinear()
