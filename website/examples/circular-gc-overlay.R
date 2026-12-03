library(ggplot2)
library(ggchord)
library(dplyr)

path <- system.file("extdata", "pUC19-gc-100.bedGraph", package = "ggchord")
windows <- read_bedgraph(path) |>
  mutate(midpoint = (start + end) / 2, span = end - start + 1)
reference <- flagship_circular_example$references[["pUC19"]]$seq_data

ggchord(reference) +
  geom_seq(geometry = "double") +
  add_track(
    geom_track_col(aes(x = midpoint, y = value, width = span), data = windows,
                   bounds = "clip", fill = "#99C9C2"),
    geom_track_line(aes(x = midpoint, y = value), data = windows,
                    colour = "#1F5961", linewidth = 0.6),
    thickness = 12
  ) +
  scale_y_continuous(name = "GC (%)", limits = c(0, 100)) +
  geom_seq_label_center(aes(label = accver)) +
  coord_circular()
