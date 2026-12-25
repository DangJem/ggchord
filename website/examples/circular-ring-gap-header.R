library(ggchord)
library(ggplot2)

refs <- data.frame(
  seq_id = c("OuterVec", "InnerVec"),
  length = c(1000, 800),
  ring = c("Outer", "Inner")
)
links <- data.frame(
  seq_id = "InnerVec", start = c(120, 460), end = c(320, 660),
  seq_id2 = "OuterVec", start2 = c(160, 540), end2 = c(380, 760),
  strand = "+", strand2 = c("+", "-")
)

ggchord(refs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "ring", order = c("Outer", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.00, angular_gap = 18, start_angle = -9) +
  layout_ring(id = "Inner", radius = 0.58, angular_gap = 26, start_angle = -13) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = strand2),
    data = links, route = "radial", crossing = "error", alpha = 0.52
  ) +
  geom_seq(linewidth = 1.6, colour = "grey25") +
  geom_seq_label(aes(label = seq_id)) +
  scale_fill_manual(name = "Strand", values = c("+" = "#2A837C", "-" = "#B54F39")) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", fit = "labels") +
  theme_ggchord_plasmid()
