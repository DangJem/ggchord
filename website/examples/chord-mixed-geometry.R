library(ggchord)

ref <- data.frame(seq_id = c("S1", "S2", "S3", "S4"), length = c(100, 85, 95, 80))
links <- data.frame(
  seq_id = c("S1", "S2", "S3"),
  start = c(15, 20, 10), end = c(40, 45, 35),
  seq_id2 = c("S2", "S4", "S4"),
  start2 = c(35, 15, 45), end2 = c(60, 40, 70)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 5)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(
    start_angle = -40,
    radius = c(S1 = 1.08, S2 = 0.82, S3 = 1.15, S4 = 1.0),
    curvature = c(S1 = 0, S2 = 1, S3 = -0.65, S4 = 0.75),
    fit = "labels", clip = "off"
  )
