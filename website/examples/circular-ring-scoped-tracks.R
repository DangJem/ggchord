library(ggchord)
library(ggplot2)

refs <- data.frame(seq_id = c("Outer", "Inner"), length = c(1000, 900))
gc_out <- data.frame(seq_id = "Outer", pos = seq(100, 900, by = 160), val = c(44, 58, 63, 47, 52, 41))
dep_in <- data.frame(seq_id = "Inner", pos = seq(100, 800, by = 140), val = c(8, 22, 16, 30, 14, 19))

ggchord(refs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(order = c("Outer", "Inner")) +
  layout_ring(id = "Outer", radius = 1.00, gap = 3) +
  layout_ring(id = "Inner", radius = 0.50) +
  layout_track(id = "sig", side = "outside", thickness = 5.5, gap = 2.0, rings = "Outer") +
  layout_track(id = "dep", side = "outside", thickness = 5.5, gap = 2.0, rings = "Inner") +
  geom_seq(linewidth = 1.4, colour = "grey30") +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = val),
    data = gc_out, track = "sig", position = "identity", baseline = 50,
    fill = "#4E8BA6", alpha = 0.45, colour = "#2A6B8F", linewidth = 0.6, inherit.aes = FALSE
  ) +
  geom_track_col(
    aes(seq_id = seq_id, pos = pos, y = val),
    data = dep_in, track = "dep", fill = "#D59B17", inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("GC%", limits = c(35, 70)), tracks = "sig") +
  scale_for(scale_y_continuous("Depth", limits = c(0, 35)), tracks = "dep") +
  scale_seq_continuous(guide = "none") +
  coord_circular(rings = "sequences", fit = "labels") +
  theme_ggchord_plasmid()
