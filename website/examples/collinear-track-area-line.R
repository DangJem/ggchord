library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
sig <- data.frame(
  seq_id = c(rep("A", 6), rep("B", 5)),
  pos = c(10, 25, 40, 55, 75, 90, 10, 25, 45, 60, 72),
  val = c(2, 5, 8, 4, 6, 3, 3, 7, 4, 6, 2)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  layout_track(id = "signal", side = "positive", thickness = 10, gap = 2.5, axis_position = "start") +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_track_area(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "signal", fill = "#709AA6", alpha = 0.4) +
  geom_track_line(aes(seq_id = seq_id, pos = pos, y = val), data = sig, track = "signal", colour = "#2A6B8F", linewidth = 0.9) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_for(scale_y_continuous("Signal", limits = c(0, 10)), tracks = "signal") +
  coord_collinear(fit = "labels", clip = "off")
