library(ggchord)

ref <- data.frame(seq_id = c("Focal", "Ref1", "Ref2", "Ref3"), length = c(100, 85, 80, 90))
hits <- data.frame(
  seq_id = "Focal", start = c(12, 38, 66), end = c(32, 58, 86),
  seq_id2 = c("Ref1", "Ref2", "Ref3"), start2 = c(15, 25, 45), end2 = c(35, 45, 65)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, avoid = "smooth", alpha = 0.45
  ) +
  geom_seq(
    aes(fill = seq_id), shape = "band",
    thickness = c(Focal = 4.2, Ref1 = 1.6, Ref2 = 1.6, Ref3 = 1.6),
    colour = "grey25"
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_fill_sequence(guide = "none") +
  coord_spokes(start_angle = 20, inner_radius = 0.25, fit = "labels", clip = "off")
