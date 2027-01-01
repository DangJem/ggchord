library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(1000, 750))
wins <- data.frame(
  instance_id = c("A_left", "A_right", "B_full"),
  row_id = c("RowA", "RowA", "RowB"),
  seq_id = c("A", "A", "B"),
  start = c(1, 650, 1),
  end = c(320, 1000, 750)
)
links <- data.frame(
  seq_id = c("A", "A"),
  instance_id = c("A_left", "A_right"),
  start = c(120, 760),
  end = c(260, 900),
  seq_id2 = c("B", "B"),
  instance_id2 = c("B_full", "B_full"),
  start2 = c(100, 480),
  end2 = c(240, 620)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = wins, gap = 18, segment_gap = 14) +
  geom_link_ribbon(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end,
        seq_id2 = seq_id2, instance_id2 = instance_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_break(shape = "zigzag", size = 3.2, colour = "#B84738") +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = instance_id),
    data = wins, anchor = "center", inherit.aes = FALSE,
    label_layout = label_layout_fixed(side = "positive", offset = 5)
  ) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
