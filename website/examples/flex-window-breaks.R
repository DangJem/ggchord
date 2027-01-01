library(ggchord)

reference <- data.frame(seq_id = "A", length = 100)
windows <- data.frame(seq_id = "A", instance_id = c("first", "last"),
                      start = c(1, 61), end = c(40, 100))
# @step windows data windows

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = windows) +
  geom_seq_arrow() +
  geom_seq_break(size = c(last = 4)) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = c(last = "negative"), offset = 5)) +
  coord_collinear(fit = "labels")
