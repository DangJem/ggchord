library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = c(20, 70), end = c(40, 75),
  seq_id2 = "B", start2 = c(30, 10), end2 = c(50, 15)
)

ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hits) +
  geom_seq_label() +
  coord_collinear()
