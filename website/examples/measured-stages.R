library(ggchord)
library(dplyr)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40,
                  seq_id2 = "B", start2 = 30, end2 = 50)

plot <- ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit, id = "observed") +
  coord_collinear()
# @step observed plot plot
snapshot <- measure_ggchord_layout(plot, width = 160, height = 110,
                                   units = "mm", device = "pdf")
result <- export_ggchord_layout(
  snapshot, layers = "observed",
  stages = c("source", "mapped", "statistic", "position", "geometry")
)
result$stage_status |>
  select(layer_id, stage, status)
