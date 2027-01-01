library(ggchord)

ref <- data.frame(seq_id = c("Focal", "Ref1", "Ref2"), length = c(100, 80, 75))
links <- data.frame(
  seq_id = c("Focal", "Focal"), start = c(15, 55), end = c(40, 80),
  seq_id2 = c("Ref1", "Ref2"), start2 = c(20, 15), end2 = c(45, 40)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq(
    aes(fill = seq_id),
    shape = "band",
    thickness = c(Focal = 4.2, Ref1 = 1.6, Ref2 = 1.6)
  ) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 5)) +
  scale_fill_sequence(guide = "none") +
  coord_chord(radius = c(Focal = 1.10, Ref1 = 0.92, Ref2 = 0.92), fit = "labels")
