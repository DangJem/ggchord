library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pDual", length = 1000) |> as_ggchord_seq(topology = "circular")
gc_df <- data.frame(
  seq_id = "pDual", pos = seq(50, 950, by = 100),
  gc = c(44, 52, 62, 58, 46, 41, 55, 64, 49, 43)
)
cls_df <- data.frame(
  seq_id = "pDual", pos = seq(50, 950, by = 100),
  state = c("Core", "Core", "Island", "Island", "Core", "Mobile", "Core", "Island", "Core", "Core")
)

ggchord(seq_df) +
  layout_track(id = "gc", side = "outside", thickness = 8, gap = 3, axis_position = "start") +
  layout_track(id = "cls", side = "inside", thickness = 4.5, gap = 2.5, axis_position = "start") +
  geom_seq(linewidth = 1.2, colour = "grey30") +
  geom_track_bar(
    aes(seq_id = seq_id, pos = pos, y = gc, fill = gc > 50),
    data = gc_df, track = "gc", stat = "identity", position = "identity", baseline = 50
  ) +
  geom_track_tile(
    aes(seq_id = seq_id, pos = pos, y = 0.5, fill = state),
    data = cls_df, track = "cls", bounds = "clip"
  ) +
  scale_for(scale_y_continuous("GC%", limits = c(35, 70), breaks = c(40, 60)), tracks = "gc") +
  scale_for(scale_fill_manual(name = "GC > 50%", values = c("TRUE" = "#B54F39", "FALSE" = "#4E8BA6")), tracks = "gc") +
  scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "cls") +
  scale_for(scale_fill_manual(name = "State", values = c(Core = "#2A837C", Island = "#D59B17", Mobile = "#8A5A8C")), layers = NULL, tracks = "cls") +
  coord_circular(radius = 0.80, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()
