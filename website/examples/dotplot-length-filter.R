library(ggchord)
library(dplyr)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = c(20, 70, 45), end = c(40, 75, 56),
  seq_id2 = "B", start2 = c(30, 10, 60), end2 = c(50, 15, 71),
  strand = "+", strand2 = c("+", "+", "-"), alignment_length = c(21, 6, 12), identity_pct = c(95, 83, 75)
)
retained <- filter(hits, alignment_length >= 10)

ggchord(reference) +
  geom_dotplot_segment(aes(colour = identity_pct, linewidth = alignment_length), data = retained) +
  layout_dotplot(x_order = "A", y_order = "B") +
  coord_dotplot()
