library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
windows <- data.frame(
  instance_id = c("top", "middle", "bottom"), seq_id = c("A", "B", "A"),
  start = 1, end = c(100, 80, 100)
)
hits <- data.frame(
  seq_id = "A", start = c(20, 70), end = c(40, 75),
  seq_id2 = "B", start2 = c(30, 10), end2 = c(50, 15),
  instance_id = c("top", "bottom"), instance_id2 = "middle"
)

# @step addresses data hits[c("seq_id", "instance_id", "seq_id2", "instance_id2")]
ggchord(reference, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = windows$instance_id, windows = windows) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        instance_id = instance_id, instance_id2 = instance_id2),
    data = hits
  ) +
  geom_seq_label(aes(label = seq_id)) +
  coord_collinear()
