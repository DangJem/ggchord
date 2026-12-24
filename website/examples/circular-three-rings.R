library(ggchord)
library(ggplot2)

# Three concentric rings linked only across adjacent corridors with a centred title
rings <- data.frame(
  seq_id = c("OuterSeq", "MidSeq", "InnerSeq"),
  length = c(1000, 900, 800),
  tier = c("Outer", "Middle", "Inner")
)
links <- data.frame(
  seq_id = c("InnerSeq", "InnerSeq", "MidSeq", "MidSeq"),
  start = c(120, 480, 140, 520), end = c(280, 660, 300, 720),
  seq_id2 = c("MidSeq", "MidSeq", "OuterSeq", "OuterSeq"),
  start2 = c(140, 520, 160, 560), end2 = c(300, 720, 340, 780),
  strand = "+", strand2 = c("+", "+", "-", "+")
)

ggchord(rings, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "tier", order = c("Outer", "Middle", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.00) +
  layout_ring(id = "Middle", radius = 0.68) +
  layout_ring(id = "Inner", radius = 0.38) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, strand = strand, strand2 = strand2, fill = strand2),
    data = links, route = "radial", crossing = "error", alpha = 0.55
  ) +
  geom_seq(linewidth = 1.5) +
  geom_seq_label(aes(label = seq_id)) +
  geom_seq_label_circle_center(aes(label = "3 concentric\nrings"), data = rings[3, , drop = FALSE]) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", fit = "labels")
