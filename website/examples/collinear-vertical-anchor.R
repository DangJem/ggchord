library(ggchord)
library(ggplot2)

# Arrange sequences vertically with curved ribbons and 5'/3' end annotations
seqs <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
links <- data.frame(
  seq_id = c("A", "A"), start = c(20, 60), end = c(40, 80),
  seq_id2 = c("B", "C"), start2 = c(25, 30), end2 = c(45, 50)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(orientation = c(B = -1)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, curvature = 0.25, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  annotation_seq_end_line(ends = "both") +
  annotation_seq_end_label(ends = "both", labels = c(start = "5'", end = "3'")) +
  geom_seq_label(aes(label = seq_id), anchor = "start") +
  scale_seq_continuous(guide = "none") +
  coord_collinear(axis = "y", align = "center", row_gap = 20, fit = "labels")
