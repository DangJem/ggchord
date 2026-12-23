library(ggchord)
library(dplyr)

reference <- data.frame(seq_id = "A", length = 15)
intervals <- data.frame(seq_id = "A", start = c(2, 5, 12), end = c(6, 9, 14))
plot <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  stat_coverage(
    aes(seq_id = seq_id, start = start, end = end),
    data = intervals, binwidth = 10, id = "windows"
  ) +
  coord_collinear()

layout <- export_ggchord_layout(plot, layers = "windows", stages = "statistic")
layout$statistic[[1]]$data |>
  select(window_start, window_end, covered, denominator, coverage, source_rows)
