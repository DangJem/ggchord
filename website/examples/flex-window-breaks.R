library(ggchord)

reference <- data.frame(accver = "A", length = 100)
windows <- data.frame(accver = "A", instance_id = c("first", "last"),
                      start = c(1, 61), end = c(40, 100))
# @step windows data windows

ggchord(reference) +
  layout_sequences(windows = windows) +
  geom_seq_arrow() +
  geom_seq_break(size = c(last = 4)) +
  geom_seq_label(label_layout = layout_label_fixed(side = c(last = "negative"), offset = 5)) +
  coord_collinear(fit = "labels")
