library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("S1", "S2", "S3"), length = c(100, 60, 80))
links <- data.frame(
  seq_id = c("S1", "S2", "S3"), start = c(15, 10, 20), end = c(65, 50, 70),
  seq_id2 = c("S1", "S2", "S3"), start2 = c(15, 10, 20), end2 = c(65, 50, 70),
  strand = "+", strand2 = "+"
)

p_small <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#2B5C7A", linewidth = 1.1
  ) +
  layout_dotplot(x_order = c("S1", "S2", "S3"), y_order = c("S1", "S2", "S3"),
                 x_gap = 5, y_gap = 5) +
  coord_dotplot() +
  labs(title = "x_gap = 5, y_gap = 5 bp")

p_wide <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#B54F39", linewidth = 1.1
  ) +
  layout_dotplot(x_order = c("S3", "S1", "S2"), y_order = c("S3", "S1", "S2"),
                 x_gap = 35, y_gap = 35) +
  coord_dotplot() +
  labs(title = "Reordered, gap = 35 bp")

ggchord_fusion(list(small = p_small, wide = p_wide)) +
  layout_fusion_grid(ncol = 2, gap = 5)
