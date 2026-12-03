library(ggplot2)
library(ggchord)
library(dplyr)

path <- system.file("extdata", "pUC19-gc-100.bedGraph", package = "ggchord")
windows <- read_bedgraph(path) |>
  mutate(midpoint = (start + end) / 2, span = end - start + 1)

ggchord(plasmid_example_pUC19) +
  geom_seq() +
  add_track(
    geom_track_col(aes(x = midpoint, y = value, width = span), data = windows,
                   bounds = "clip"),
    geom_track_line(aes(x = midpoint, y = value), data = windows),
    thickness = 12
  ) +
  scale_y_continuous(name = "GC (%)", limits = c(0, 100)) +
  coord_circular()
