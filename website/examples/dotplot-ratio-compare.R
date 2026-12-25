library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("Query", "Subject"), length = c(1000, 300))
links <- data.frame(
  seq_id = "Query", start = c(80, 420, 740), end = c(260, 620, 910),
  seq_id2 = "Subject", start2 = c(20, 70, 110), end2 = c(200, 270, 280),
  strand = "+", strand2 = c("+", "-", "+")
)

p_equal <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#2B5C7A", linewidth = 1.2
  ) +
  layout_dotplot(x_order = "Query", y_order = "Subject") +
  coord_dotplot(ratio = 1) +
  labs(title = "ratio = 1 (true 45° slope)")

p_stretch <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#B54F39", linewidth = 1.2
  ) +
  layout_dotplot(x_order = "Query", y_order = "Subject") +
  coord_dotplot(ratio = 2.5) +
  labs(title = "ratio = 2.5 (stretched Y)")

ggchord_fusion(list(equal = p_equal, stretch = p_stretch)) +
  layout_fusion_grid(ncol = 1, heights = c(1, 1.3), gap = 4)
