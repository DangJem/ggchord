library(ggchord)
library(ggplot2)

refs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(1000, 800, 900, 750),
  ring_group = c("Outer", "Outer", "Inner", "Inner")
)

genes <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  start = c(180, 140, 200, 120),
  end = c(520, 460, 560, 420),
  strand = c("+", "-", "+", "+")
)

cross_links <- data.frame(
  seq_id = c("A1", "A2"),
  start = c(200, 160),
  end = c(480, 420),
  seq_id2 = c("B1", "B2"),
  start2 = c(220, 150),
  end2 = c(520, 390),
  strand = "+",
  strand2 = c("+", "-"),
  identity_pct = c(96, 84)
)

signal <- data.frame(
  seq_id = rep(refs$seq_id, each = 5),
  pos = unlist(lapply(refs$length, function(L) round(seq(80, L - 80, length.out = 5)))),
  value = c(2, 5, 4, 6, 3, 3, 4, 7, 5, 2, 12, 24, 18, 28, 15, 10, 20, 26, 19, 14)
)

ggchord(refs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "ring_group", order = c("Outer", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.0, gap = 4) +
  layout_ring(id = "Inner", radius = 0.56) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = cross_links, route = "radial", crossing = "allow",
    alpha = 0.55, colour = NA, id = "links"
  ) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "links") +
  geom_seq(thickness = 1.6, colour = "#2D363A") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, position = position_offset(1.8), thickness = 2.0, id = "genes"
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  layout_track("signal", side = "outside", thickness = 5, gap = 3.5) +
  geom_track_line(
    aes(seq_id = seq_id, x = pos, y = value),
    data = signal, track = "signal", colour = "#2A6B78", linewidth = 0.5,
    inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring") +
  geom_seq_label(
    aes(label = seq_id), size = 3.1, fontface = "bold",
    label_layout = label_fixed(offset = 10, orientation = "tangent")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", angular_gap = 14, fit = "labels", clip = "off") +
  theme_ggchord_minimal()
