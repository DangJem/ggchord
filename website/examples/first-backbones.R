library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))

ggchord(reference) +
  geom_seq_arrow() +
  geom_seq_label() +
  coord_chord()
