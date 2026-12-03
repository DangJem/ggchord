library(ggchord)
library(dplyr)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70), qend = c(40, 75),
  saccver = "B", sstart = c(30, 10), send = c(50, 15)
)

midpoints <- hits |>
  transmute(qaccver, saccver,
            qpos = floor((qstart + qend) / 2),
            spos = floor((sstart + send) / 2))

ggchord(reference) +
  geom_seq() +
  geom_link_line(data = midpoints) +
  geom_seq_label() +
  coord_collinear()
