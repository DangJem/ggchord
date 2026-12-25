library(ggchord)
library(ggplot2)

# Stack bar, step, path, tile, and interval track geometries on one sequence
seq_df <- data.frame(seq_id = "R", length = 100)
sig <- data.frame(
  seq_id = "R", pos = c(10, 30, 50, 70, 90),
  gc = c(42, 58, 64, 46, 54), band = c("AT", "GC", "GC", "AT", "GC")
)
spans <- data.frame(seq_id = "R", start = c(15, 58), end = c(42, 86), type = c("CDS", "promoter"))

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", thickness = 1.6) +
  layout_track("bar", side = "positive", order = 1, thickness = 9, gap = 2.5) +
  geom_track_bar(aes(seq_id = seq_id, pos = pos, y = gc), data = sig, track = "bar",
                 stat = "identity", position = "identity", baseline = 50, width = 14, inherit.aes = FALSE) +
  layout_track("step", side = "positive", order = 2, thickness = 8, gap = 2.5) +
  geom_track_step(aes(seq_id = seq_id, pos = pos, y = gc), data = sig, track = "step", colour = "#B84738", inherit.aes = FALSE) +
  layout_track("path", side = "positive", order = 3, thickness = 8, gap = 2.5) +
  geom_track_path(aes(seq_id = seq_id, pos = pos, y = gc), data = sig, track = "path", colour = "#4F5D8A", inherit.aes = FALSE) +
  layout_track("tile", side = "negative", order = 1, thickness = 4.5, gap = 2.5) +
  geom_track_tile(aes(seq_id = seq_id, pos = pos, y = 0.5, fill = band), data = sig, track = "tile", width = 18, height = 0.85, inherit.aes = FALSE, id = "tiles") +
  scale_for(scale_y_continuous("Tile", limits = c(0, 1), breaks = NULL), tracks = "tile") +
  layout_track("span", side = "negative", order = 2, thickness = 6, gap = 2.5) +
  geom_track_interval(aes(seq_id = seq_id, start = start, end = end, fill = type), data = spans, track = "span", inherit.aes = FALSE, id = "spans") +
  scale_for(scale_fill_feature_type(name = "Interval"), layers = "spans") +
  coord_collinear(fit = "labels")
