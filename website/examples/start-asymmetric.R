library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit_wide <- data.frame(
  seq_id = "A", start = 20, end = 50,
  seq_id2 = "B", start2 = 30, end2 = 50
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit_wide
  ) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  coord_chord(fit = "labels")
