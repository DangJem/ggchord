library(ggplot2)
library(ggchord)
library(dplyr)

pair <- c("MT108731.1", "MT118296.1")
reference <- seq_data_example |>
  filter(accver %in% pair)
hits <- ribbon_data_example |>
  filter(qaccver == pair[1], saccver == pair[2])
plot <- ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hits, id = "observed") +
  coord_collinear()
snapshot <- measure_ggchord_layout(plot, width = 160, height = 110,
                                   units = "mm", device = "pdf")
result <- export_ggchord_layout(
  snapshot, layers = "observed",
  stages = c("source", "mapped", "statistic", "position", "geometry")
)
result$stage_status |>
  select(layer_id, stage, status)
