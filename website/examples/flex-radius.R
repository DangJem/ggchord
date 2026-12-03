library(ggchord)

ggchord(seq_data_example) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  layout_sequences(radius = c("MT118296.1" = 0.72)) +
  coord_chord()
