library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
links <- data.frame(
  seq_id = c("A", "B"), start = c(15, 20), end = c(45, 50),
  seq_id2 = c("B", "C"), start2 = c(40, 20), end2 = c(70, 50)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, fill_mode = "endpoint",
    fill_from = "#2A837C", fill_to = "#D59B17",
    tip = "to", tip_length = 2.6, alpha = 0.68
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_sequence(guide = "none") +
  coord_chord(fit = "labels")
