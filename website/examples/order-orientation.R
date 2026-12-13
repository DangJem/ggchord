library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

ggchord(reference) +
  layout_sequences(order = c("B", "A"), orientation = c(A = -1, B = 1)) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  coord_collinear()
