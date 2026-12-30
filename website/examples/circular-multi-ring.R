library(ggchord)
library(ggplot2)

# Allocate two sequence groups onto concentric rings with per-ring track scaling
refs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(1000, 800, 900, 750),
  ring_group = c("Outer", "Outer", "Inner", "Inner")
)
cross_links <- data.frame(
  seq_id = c("A1", "A2"), start = c(200, 160), end = c(480, 420),
  seq_id2 = c("B1", "B2"), start2 = c(220, 150), end2 = c(520, 390),
  strand = "+", strand2 = c("+", "-")
)
signal <- data.frame(
  seq_id = rep(refs$seq_id, each = 5),
  pos = unlist(lapply(refs$length, function(L) round(seq(100, L - 100, length.out = 5)))),
  value = c(2, 5, 4, 6, 3, 3, 4, 7, 5, 2, 12, 24, 18, 28, 15, 10, 20, 26, 19, 14)
)

ggchord(refs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "ring_group", order = c("Outer", "Inner"))) +
  layout_ring(id = "Outer", radius = 1.0, angular_gap = 10) +
  layout_ring(id = "Inner", radius = 0.56, angular_gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, strand = strand, strand2 = strand2),
    data = cross_links, route = "radial", crossing = "allow", alpha = 0.5
  ) +
  geom_seq(linewidth = 1.4) +
  layout_track("signal", side = "outside", thickness = 6, gap = 2.5) +
  geom_track_line(aes(seq_id = seq_id, pos = pos, y = value), data = signal, track = "signal", inherit.aes = FALSE) +
  scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring") +
  geom_seq_label(aes(label = seq_id)) +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "groups", fit = "labels")
