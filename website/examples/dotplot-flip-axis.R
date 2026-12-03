library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(
  qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50,
  qstrand = "+", sstrand = "+"
)

ggchord(reference) +
  geom_alignment_segment(data = hit) +
  layout_dotplot(x_order = "A", y_order = "B", y_orientation = -1) +
  coord_dotplot(expand = TRUE)
