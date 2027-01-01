library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 85, 80))
hits <- data.frame(
  seq_id = "A", start = c(18, 52), end = c(40, 74),
  seq_id2 = c("B", "C"), start2 = c(20, 22), end2 = c(42, 44),
  identity_pct = c(96, 84)
)
genes <- data.frame(
  seq_id = c("A", "B", "C"), start = c(48, 52, 48), end = c(80, 76, 70),
  strand = c("+", "-", "+")
)
depth <- data.frame(
  seq_id = c(rep("A", 4), rep("B", 4), rep("C", 4)),
  pos = c(15, 40, 65, 90, 15, 35, 55, 75, 15, 35, 55, 70),
  val = c(4, 9, 6, 3, 5, 8, 4, 7, 3, 6, 8, 4)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_track(id = "depth", side = "positive", thickness = 6.5, gap = 2.5, axis_position = "start") +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, id = "hits", alpha = 0.55
  ) +
  geom_seq_arrow(linewidth = 1.1, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand(clearance = 2)
  ) +
  geom_track_col(
    aes(seq_id = seq_id, pos = pos, y = val),
    data = depth, track = "depth", fill = "#709AA6"
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth") +
  coord_spokes(inner_radius = 0.25, fit = "labels", clip = "off")
