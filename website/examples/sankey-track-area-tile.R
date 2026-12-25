library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
gc_df <- data.frame(
  seq_id = c(rep("A", 5), rep("B", 5)),
  pos = c(10, 30, 50, 70, 90, 10, 28, 46, 64, 82),
  gc = c(42, 58, 64, 46, 56, 48, 61, 53, 41, 57)
)
cls_df <- data.frame(
  seq_id = gc_df$seq_id,
  pos = gc_df$pos,
  class = c("Core", "Island", "Island", "Core", "Mobile",
            "Core", "Core", "Island", "Core", "Mobile")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_track(id = "gc", side = "negative", thickness = 5.5, gap = 2.5, axis_position = "start") +
  layout_track(id = "class", side = "positive", thickness = 3.5, gap = 2.0, axis_position = "start") +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc),
    data = gc_df, track = "gc", stat = "identity", position = "identity", baseline = 50,
    fill = "#4E8BA6", alpha = 0.45, colour = "#2A6B8F", linewidth = 0.6
  ) +
  geom_track_tile(
    aes(seq_id = seq_id, pos = pos, y = 0.5, fill = class),
    data = cls_df, track = "class", bounds = "clip"
  ) +
  geom_seq_label(aes(label = seq_id)) +
  scale_for(scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60)), tracks = "gc") +
  scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class") +
  scale_for(scale_fill_manual(name = "Class", values = c(Core = "#2A837C", Island = "#D59B17", Mobile = "#8A5A8C")), layers = NULL, tracks = "class") +
  layout_sequences(gap = 20) +
  coord_sankey(column_gap = 52, fit = "labels", clip = "off")
