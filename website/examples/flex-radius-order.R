library(ggchord)

display_order <- c("OQ646790.1", "MT108731.1", "MT118296.1", "OR222515.1")
backbones <- ggchord(seq_data_example) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  coord_chord()

by_name <- backbones +
  layout_sequences(order = display_order, radius = c("MT118296.1" = 0.72))
by_order <- backbones +
  layout_sequences(order = display_order, radius = c(1, 0.72, 1, 1))

ggchord_fusion(list(by_name = by_name, by_order = by_order))
