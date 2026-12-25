library(ggchord)
library(ggplot2)

# Group radiating spokes into two clades and attach a quantitative area track
seqs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(100, 90, 100, 85),
  clade = c("Group 1", "Group 1", "Group 2", "Group 2")
)
links <- data.frame(
  seq_id = c("A1", "A2", "B1"), start = c(20, 25, 20), end = c(45, 50, 45),
  seq_id2 = c("A2", "B1", "B2"), start2 = c(25, 30, 25), end2 = c(50, 55, 50)
)
gc <- data.frame(
  seq_id = rep(seqs$seq_id, each = 5),
  pos = rep(c(10, 30, 50, 70, 85), times = 4),
  gc_pct = c(44, 58, 62, 48, 45, 42, 52, 60, 50, 46, 48, 60, 55, 43, 47, 45, 56, 61, 49, 44)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "clade", order = c("Group 1", "Group 2")), group_gap = 28) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, avoid = "smooth", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = clade), linewidth = 1.2) +
  layout_track("gc", side = "positive", thickness = 5.5, gap = 2.5) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc_pct),
    data = gc, track = "gc", position = "identity", baseline = 50,
    fill = "#2B7A78", alpha = 0.35, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60)), tracks = "gc") +
  geom_seq_label(aes(label = seq_id), anchor = "end") +
  scale_seq_continuous(guide = "none") +
  coord_spokes(inner_radius = 0.25, curvature = 0.12, fit = "labels")
