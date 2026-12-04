library(ggchord)
library(dplyr)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40,
                  saccver = "B", sstart = 30, send = 50)

plot <- ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit, id = "observed") +
  coord_collinear()
layout <- export_ggchord_layout(plot, layers = "observed", stages = "source")
layout$source[[1]]$data |>
  select(qaccver, saccver, qstart, qend, sstart, send)
