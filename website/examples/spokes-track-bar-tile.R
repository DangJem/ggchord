library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 80))
gc_df <- data.frame(
  seq_id = c(rep("A", 5), rep("B", 5), rep("C", 4)),
  pos = c(10, 30, 50, 70, 90, 10, 28, 46, 64, 82, 10, 30, 50, 70),
  gc = c(42, 58, 64, 46, 56, 48, 61, 53, 41, 57, 45, 59, 43, 55)
)
cls_df <- data.frame(
  seq_id = gc_df$seq_id,
  pos = gc_df$pos,
  class = c("Core", "Island", "Island", "Core", "Mobile",
            "Core", "Core", "Island", "Core", "Mobile",
            "Core", "Island", "Core", "Core")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_track(id = "gc", side = "positive", thickness = 7, gap = 3, axis_position = "start") +
  layout_track(id = "class", side = "negative", thickness = 3.5, gap = 2, axis_position = "start") +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_track_bar(
    aes(seq_id = seq_id, pos = pos, y = gc, fill = gc > 50),
    data = gc_df, track = "gc", stat = "identity", position = "identity", baseline = 50
  ) +
  geom_track_tile(
    aes(seq_id = seq_id, pos = pos, y = 0.5, fill = class),
    data = cls_df, track = "class", bounds = "clip"
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_for(scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60)), tracks = "gc") +
  scale_for(scale_fill_manual(name = "GC > 50%", values = c("TRUE" = "#B54F39", "FALSE" = "#4E8BA6")), tracks = "gc") +
  scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class") +
  scale_for(scale_fill_manual(name = "Class", values = c(Core = "#2A837C", Island = "#D59B17", Mobile = "#8A5A8C")), layers = NULL, tracks = "class") +
  coord_spokes(inner_radius = 0.28, fit = "labels", clip = "off")
