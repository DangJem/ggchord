library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
windows <- data.frame(
  instance_id = c("A_copy1", "B_mid", "A_copy2"),
  seq_id = c("A", "B", "A"),
  start = c(1, 1, 1),
  end = c(100, 80, 100)
)
links <- data.frame(
  seq_id = c("A", "A"), instance_id = c("A_copy1", "A_copy2"),
  start = c(15, 60), end = c(35, 80),
  seq_id2 = c("B", "B"), instance_id2 = c("B_mid", "B_mid"),
  start2 = c(10, 45), end2 = c(30, 65)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = windows, gap = 14) +
  geom_link_ribbon(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end,
        seq_id2 = seq_id2, instance_id2 = instance_id2, start2 = start2, end2 = end2,
        fill = instance_id),
    data = links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = instance_id),
    data = windows, label_layout = label_layout_fixed(offset = 7)
  ) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels")
