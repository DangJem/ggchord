library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 60))
links <- data.frame(
  seq_id = "A", start = c(10, 55), end = c(35, 80),
  seq_id2 = "B", start2 = c(8, 25), end2 = c(33, 50),
  strand = "+", strand2 = c("+", "-")
)

base_plot <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, colour = "#2B5C7A", linewidth = 1.2
  ) +
  layout_dotplot(x_order = "A", y_order = "B")

p_sq <- base_plot + coord_dotplot(ratio = 1) + labs(title = "ratio = 1 (1 bp : 1 bp)")
p_exp <- base_plot + coord_dotplot(ratio = 1, expand = TRUE) + labs(title = "expand = TRUE")
p_free <- base_plot + coord_dotplot(ratio = NULL) + labs(title = "ratio = NULL (fill panel)")

ggchord_fusion(list(sq = p_sq, exp = p_exp, free = p_free)) +
  layout_fusion_grid(ncol = 3, gap = 4)
