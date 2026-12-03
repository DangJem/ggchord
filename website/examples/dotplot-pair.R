library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70, 45), qend = c(40, 75, 56),
  saccver = "B", sstart = c(30, 10, 60), send = c(50, 15, 71),
  qstrand = "+", sstrand = c("+", "+", "-")
)

ggchord(reference) +
  geom_alignment_segment(data = hits) +
  layout_dotplot(x_order = "A", y_order = "B") +
  coord_dotplot(expand = TRUE)
