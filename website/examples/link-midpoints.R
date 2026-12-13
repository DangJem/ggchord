library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
points <- data.frame(seq_id = "A", pos = c(30, 72), seq_id2 = "B", pos2 = c(40, 12))

ggchord(reference) +
  geom_seq_arrow() +
  geom_link_line(data = points) +
  geom_seq_label() +
  coord_collinear()
