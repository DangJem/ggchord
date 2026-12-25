library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
hits <- data.frame(
  seq_id = "A", start = c(18, 52), end = c(40, 74),
  seq_id2 = "B", start2 = c(20, 48), end2 = c(42, 70),
  identity_pct = c(96, 84)
)
genes <- data.frame(seq_id = c("A", "B"), start = c(48, 52), end = c(80, 76), strand = c("+", "-"))
depth <- data.frame(
  seq_id = c(rep("A", 4), rep("B", 4)),
  pos = c(15, 40, 65, 90, 15, 35, 55, 75),
  val = c(4, 9, 6, 3, 5, 8, 4, 7)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_track(id = "depth", side = "negative", thickness = 7, gap = 3, axis_position = "start") +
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
  geom_seq_label(aes(label = seq_id)) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_for(scale_y_continuous("Depth", limits = c(0, 10)), tracks = "depth") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 48, fit = "labels", clip = "off")
