library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

ggchord(reference) +
  layout_sequences(order = c("B", "A"), orientation = c(A = -1, B = 1)) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  coord_collinear()
