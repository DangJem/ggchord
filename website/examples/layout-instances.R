library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
windows <- data.frame(
  instance_id = c("top", "middle", "bottom"), accver = c("A", "B", "A"),
  start = 1, end = c(100, 80, 100)
)
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70), qend = c(40, 75),
  saccver = "B", sstart = c(30, 10), send = c(50, 15),
  qinstance = c("top", "bottom"), sinstance = "middle"
)

# @step addresses data hits[c("qaccver", "qinstance", "saccver", "sinstance")]
ggchord(reference) +
  layout_sequences(order = windows$instance_id, windows = windows) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hits) +
  geom_seq_label(aes(label = accver)) +
  coord_collinear()
