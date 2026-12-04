library(ggchord)

reference <- data.frame(accver = c("A", "B", "C"), length = c(100, 80, 60))

display_order <- c("B", "A", "C")
# @step order data data.frame(slot = seq_along(display_order), accver = display_order)
backbones <- ggchord(reference) +
  geom_seq_arrow() +
  geom_seq_label() +
  coord_chord()

by_name <- backbones +
  layout_sequences(order = display_order, radius = c("B" = 0.72))
by_order <- backbones +
  layout_sequences(order = display_order, radius = c(1, 0.72, 1))

ggchord_fusion(list(by_name = by_name, by_order = by_order))
