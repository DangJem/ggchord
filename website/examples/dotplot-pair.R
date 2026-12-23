library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = c(20, 70, 45), end = c(40, 75, 56),
  seq_id2 = "B", start2 = c(30, 10, 60), end2 = c(50, 15, 71),
  strand = "+", strand2 = c("+", "+", "-")
)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = hits
  ) +
  layout_dotplot(x_order = "A", y_order = "B") +
  coord_dotplot(expand = TRUE)
