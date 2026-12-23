library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = "A", length = 15)
intervals <- data.frame(seq_id = "A", start = c(2, 5, 12), end = c(6, 9, 14))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  layout_track("coverage", thickness = 12) +
  geom_track_col(
    aes(seq_id = seq_id, start = start, end = end),
    data = intervals, stat = "coverage", binwidth = 10, track = "coverage"
  ) +
  scale_y_continuous(limits = c(0, 1), name = "Covered fraction") +
  coord_collinear()
