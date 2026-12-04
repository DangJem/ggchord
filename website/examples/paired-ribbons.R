library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70), qend = c(40, 75),
  saccver = "B", sstart = c(30, 10), send = c(50, 15)
)

ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hits) +
  geom_seq_label() +
  coord_collinear()
