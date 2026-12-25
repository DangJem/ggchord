library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("Chr1", "Chr2"), length = c(100, 100))
links <- data.frame(
  seq_id = c("Chr1", "Chr2"), start = c(15, 20), end = c(75, 80),
  seq_id2 = c("Chr1", "Chr2"), start2 = c(15, 20), end2 = c(75, 80),
  strand = "+", strand2 = "+"
)

p_all <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#2B5C7A", linewidth = 1.2
  ) +
  layout_dotplot(x_gap = 15, y_gap = 15) +
  coord_dotplot() +
  labs(title = "Both forward (+1)")

p_named <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#B54F39", linewidth = 1.2
  ) +
  layout_dotplot(
    x_orientation = c(Chr1 = 1, Chr2 = -1),
    y_orientation = c(Chr1 = 1, Chr2 = 1),
    x_gap = 15, y_gap = 15
  ) +
  coord_dotplot() +
  labs(title = "Only Chr2 flipped on X")

ggchord_fusion(list(all = p_all, named = p_named)) +
  layout_fusion_grid(ncol = 2, gap = 5)
