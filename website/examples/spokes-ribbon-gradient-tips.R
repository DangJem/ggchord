library(ggchord)

ref <- data.frame(seq_id = c("Source", "Target_1", "Target_2"), length = c(100, 90, 85))
hits <- data.frame(
  seq_id = "Source", start = c(15, 58), end = c(38, 82),
  seq_id2 = c("Target_1", "Target_2"), start2 = c(20, 30), end2 = c(44, 56)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, fill_mode = "endpoint",
    fill_from = "#2A6B8F", fill_to = "#C97C4B",
    tip = "to", tip_length = 3.0, alpha = 0.72
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_spokes(start_angle = 15, inner_radius = 0.25, fit = "labels", clip = "off")
