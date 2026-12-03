library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))

ggchord(reference) +
  geom_seq() +
  geom_seq_label(label_layout = layout_label_fixed(
    side = "negative", offset = c("A" = 18)
  )) +
  coord_chord()
