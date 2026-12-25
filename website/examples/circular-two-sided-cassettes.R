library(ggchord)
library(ggplot2)

refs <- data.frame(seq_id = c("Outer", "Middle", "Inner"), length = c(1000, 900, 800))
links <- data.frame(
  seq_id = c("Inner", "Middle"), start = c(180, 560), end = c(380, 740),
  seq_id2 = c("Middle", "Outer"), start2 = c(200, 620), end2 = c(400, 810),
  strand = "+", strand2 = c("+", "-")
)
feats <- data.frame(
  seq_id = c("Middle", "Middle"),
  start = c(200, 560), end = c(400, 740),
  strand = c("+", "-"), name = c("lacZ", "f1 ori")
)

ggchord(refs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = c("Outer", "Middle", "Inner")) +
  layout_ring(id = "Outer", radius = 1.00, gap = 6) +
  layout_ring(id = "Middle", radius = 0.66, gap = 6) +
  layout_ring(id = "Inner", radius = 0.32) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = strand2),
    data = links, route = "radial", crossing = "error", alpha = 0.45,
    position = position_offset_ends(offset = -1.2, offset2 = -1.2)
  ) +
  geom_seq(linewidth = 1.2, colour = "grey30") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = feats, thickness = 1.8,
    position = position_offset(~ ifelse(name == "lacZ", -1.2, 1.2))
  ) +
  scale_fill_manual(name = "Orientation", values = c("+" = "#2A837C", "-" = "#B54F39")) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "sequences", fit = "geometry") +
  theme_ggchord_plasmid()
