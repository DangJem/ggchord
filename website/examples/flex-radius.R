library(ggchord)

reference <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_seq_label(aes(label = seq_id)) +
  coord_chord(radius = c("B" = 0.72))
