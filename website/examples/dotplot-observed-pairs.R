library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(
  seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50,
  strand = "+", strand2 = "+"
)

ggchord(reference) +
  geom_dotplot_segment(data = hit) +
  layout_dotplot(x_order = c("A", "B"), y_order = c("A", "B"), x_gap = 5, y_gap = 5) +
  coord_dotplot()
