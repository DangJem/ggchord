library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "ORF_region", length = 120)
orfs <- data.frame(
  seq_id = "ORF_region",
  start = c(10, 22, 40, 15, 48, 65),
  end = c(48, 70, 92, 55, 86, 110),
  strand = c("+", "+", "+", "-", "-", "-"),
  frame = c(1, 2, 3, -1, -2, -3)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = factor(frame)),
    data = orfs,
    position = position_lanes_frame(frame = "frame", clearance = 2, lane_gap = 1.2)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 16)) +
  scale_fill_discrete(name = "Frame") +
  coord_collinear(fit = "labels", clip = "off")
