library(ggchord)

reference <- data.frame(accver = c("A", "B", "C"), length = c(100, 80, 60))

ggchord(reference) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  layout_sequences(radius = c("B" = 0.72)) +
  coord_chord()
