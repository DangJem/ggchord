library(ggchord)

reference <- data.frame(accver = c("A", "B", "C"), length = c(100, 80, 60))

ggchord(reference) +
  geom_seq_arrow() +
  geom_seq_label() +
  layout_sequences(radius = c("B" = 0.72)) +
  coord_chord()
