library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 85))
genes <- data.frame(
  seq_id = c("A", "A", "A", "B", "B", "C"),
  start = c(12, 32, 62, 20, 50, 28),
  end = c(38, 56, 86, 46, 78, 66),
  strand = c("+", "-", "+", "+", "-", "+")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, position = position_lanes_strand(clearance = 2.0, lane_gap = 1.2)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_fill_strand(name = "Strand") +
  coord_spokes(inner_radius = 0.25, fit = "labels", clip = "off")
