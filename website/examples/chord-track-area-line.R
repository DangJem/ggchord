library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
sig <- data.frame(
  seq_id = c(rep("A", 5), rep("B", 4)),
  pos = c(10, 30, 50, 70, 90, 10, 30, 55, 72),
  val = c(2, 6, 8, 4, 3, 5, 7, 3, 6)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  layout_track("signal", side = "positive", thickness = 11, gap = 3, axis_position = "start") +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = val),
    data = sig, track = "signal", fill = "#2A837C", alpha = 0.35
  ) +
  geom_track_line(
    aes(seq_id = seq_id, pos = pos, y = val),
    data = sig, track = "signal", colour = "#185A55", linewidth = 0.7
  ) +
  scale_for(scale_y_continuous("Signal", limits = c(0, 10), breaks = c(0, 5, 10)), tracks = "signal") +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = "negative", offset = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels", clip = "off")
