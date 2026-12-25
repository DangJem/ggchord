library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 100))
reads <- data.frame(
  seq_id = c("A", "A", "A", "B", "B"),
  start = c(10, 15, 45, 25, 30),
  end = c(35, 55, 70, 60, 80)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  layout_track(id = "cov", side = "positive", thickness = 10, gap = 2, axis_position = "start") +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_track_col(
    aes(seq_id = seq_id, start = start, end = end, y = ggplot2::after_stat(mean_depth)),
    data = reads, track = "cov", stat = "coverage", binwidth = 20, fill = "#2A837C"
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_for(scale_y_continuous("Mean depth", limits = c(0, 3)), tracks = "cov") +
  coord_collinear(fit = "labels", clip = "off")
