library(ggchord)

reference <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))

display_order <- c("B", "A", "C")
# @step order data data.frame(slot = seq_along(display_order), seq_id = display_order)
backbones <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_seq_label(aes(label = seq_id))

by_name <- backbones +
  layout_sequences(order = display_order) +
  coord_chord(radius = c("B" = 0.72))
by_order <- backbones +
  layout_sequences(order = display_order) +
  coord_chord(radius = c(1, 0.72, 1))

ggchord_fusion(list(by_name = by_name, by_order = by_order))
