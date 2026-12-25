library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 900))
genes <- data.frame(
  seq_id = c("A", "A", "B", "B"),
  start = c(180, 360, 220, 460),
  end = c(300, 490, 340, 600),
  strand = c("+", "-", "+", "+")
)

overview <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes, fill = "#4A6E82") +
  coord_chord(start_angle = 0, fit = "labels") +
  labs(title = "Chord overview")

regions <- data.frame(
  seq_id = c("A", "B"),
  start = c(150, 200),
  end = c(520, 620)
)

fusion_magnify_auto(
  overview,
  regions,
  detail_coord = coord_spokes(start_angle = 90, inner_radius = 0.25, fit = "labels"),
  level = "feature",
  layout = layout_fusion_grid(ncol = 1, heights = c(1.25, 0.85), gap = 6),
  detail = function(p) p + labs(title = "Spokes detail (two windows)") + theme(legend.position = "none")
)
