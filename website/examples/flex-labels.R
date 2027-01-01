library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(
    side = "negative", offset = c(A = 18, B = 4)
  )) +
  coord_chord()
