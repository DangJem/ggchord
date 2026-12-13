library(ggchord)

reference <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))
hits <- data.frame(
  seq_id = "A", start = c(20, 70), end = c(40, 75),
  seq_id2 = c("B", "C"), start2 = c(30, 10), end2 = c(50, 15)
)

ggchord(reference) +
  geom_seq_arrow(aes(colour = seq_id)) +
  geom_link_ribbon(data = hits) +
  coord_spokes(start_angle = 90, fit = "labels")
