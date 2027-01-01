library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 60))
links <- data.frame(seq_id = "A", start = 20, end = 45, seq_id2 = "B", start2 = 25, end2 = 50)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = c(A = 6, B = 28, C = 12)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 4)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels")
