library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
points <- data.frame(qaccver = "A", qpos = c(30, 72), saccver = "B", spos = c(40, 12))

ggchord(reference) +
  geom_seq_arrow() +
  geom_link_line(data = points) +
  geom_seq_label() +
  coord_collinear()
