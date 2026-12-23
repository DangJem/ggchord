library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
points <- data.frame(seq_id = "A", pos = c(30, 72), seq_id2 = "B", pos2 = c(40, 12))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
    data = points
  ) +
  geom_seq_label(aes(label = seq_id)) +
  coord_collinear()
