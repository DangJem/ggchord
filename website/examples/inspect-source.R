library(ggchord)
library(dplyr)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40,
                  seq_id2 = "B", start2 = 30, end2 = 50)

plot <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, id = "observed"
  ) +
  coord_collinear()
layout <- export_ggchord_layout(plot, layers = "observed", stages = "source")
layout$source[[1]]$data |>
  select(seq_id, seq_id2, start, end, start2, end2)
