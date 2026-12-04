library(ggchord)
library(dplyr)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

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
