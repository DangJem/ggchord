library(ggchord)

ref <- data.frame(seq_id = c("Row1", "Row2", "Row3"), length = c(100, 95, 100))
adj <- data.frame(
  seq_id = c("Row1", "Row2"), start = c(15, 20), end = c(38, 45),
  seq_id2 = c("Row2", "Row3"), start2 = c(20, 25), end2 = c(45, 50)
)
cross <- data.frame(
  seq_id = "Row1", start = 60, end = 82,
  seq_id2 = "Row3", start2 = 62, end2 = 84
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = adj, fill = "#4E8BA6", alpha = 0.5
  ) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = cross, fill = "#C97C4B", alpha = 0.45, linetype = "dashed",
    curvature = 0.35
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.15,
                 label_layout = label_layout_fixed(side = "positive", offset = 0, offset_along = -3)) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
