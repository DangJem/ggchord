library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
gc_df <- data.frame(
  seq_id = c(rep("A", 5), rep("B", 4)),
  pos = c(10, 30, 50, 70, 90, 10, 30, 55, 72),
  gc = c(42, 58, 66, 46, 52, 40, 62, 55, 44)
)
tile_df <- data.frame(
  seq_id = c(rep("A", 5), rep("B", 4)),
  pos = c(10, 30, 50, 70, 90, 10, 30, 50, 70),
  cls = c("Low", "High", "High", "Low", "Mid", "Low", "High", "Mid", "Low")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  geom_seq_arrow(linewidth = 1.1) +
  layout_track("gc", side = "positive", order = 1, thickness = 10, gap = 3) +
  geom_track_bar(
    aes(seq_id = seq_id, pos = pos, y = gc),
    data = gc_df, track = "gc", stat = "identity", position = "identity", baseline = 50,
    fill = "#2B5C7A", alpha = 0.75
  ) +
  scale_for(scale_y_continuous("GC (%)", limits = c(35, 70)), tracks = "gc") +
  layout_track("class", side = "negative", order = 1, thickness = 4.5, gap = 2.5) +
  geom_track_tile(
    aes(seq_id = seq_id, pos = pos, y = 0.5, fill = cls),
    data = tile_df, track = "class", width = 18, height = 0.9
  ) +
  scale_for(scale_y_continuous(NULL, limits = c(0, 1), breaks = NULL), tracks = "class") +
  scale_for(scale_fill_manual(
    name = "Class", values = c(Low = "#DAE9E5", Mid = "#70A9A1", High = "#1D5B5C")
  ), layers = NULL, tracks = "class") +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = "negative", offset = 10)) +
  coord_chord(fit = "labels", clip = "off")
