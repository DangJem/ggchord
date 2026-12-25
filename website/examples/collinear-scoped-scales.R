library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = 15, end = 45,
  seq_id2 = "B", start2 = 20, end2 = 50,
  identity_pct = 92
)
genes <- data.frame(
  seq_id = c("A", "B"), start = c(55, 52), end = c(85, 74),
  strand = c("+", "-")
)
depth <- data.frame(
  seq_id = c(rep("A", 4), rep("B", 4)),
  pos = c(15, 40, 65, 90, 15, 35, 55, 72),
  val = c(4, 9, 6, 3, 5, 8, 4, 7)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 24) +
  layout_track(id = "depth", side = "positive", thickness = 9, gap = 3, axis_position = "start") +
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
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth") +
  coord_collinear(fit = "labels", clip = "off")
