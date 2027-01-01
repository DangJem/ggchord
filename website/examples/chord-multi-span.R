library(ggchord)

reference <- data.frame(
  seq_id = c("A", "B", "C"),
  length = c(120, 90, 60)
)
links <- data.frame(
  seq_id = c("A", "A", "B"),
  start = c(15, 75, 20),
  end = c(45, 90, 40),
  seq_id2 = c("B", "C", "C"),
  start2 = c(50, 10, 35),
  end2 = c(80, 25, 50)
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 4)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels")
