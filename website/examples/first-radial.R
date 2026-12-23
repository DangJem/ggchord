library(ggchord)

reference <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))
hits <- data.frame(
  seq_id = "A", start = c(20, 70), end = c(40, 75),
  seq_id2 = c("B", "C"), start2 = c(30, 10), end2 = c(50, 15)
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits
  ) +
  coord_spokes(start_angle = 90, fit = "labels")
