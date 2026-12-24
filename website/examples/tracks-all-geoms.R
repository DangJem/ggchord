library(ggchord)
library(ggplot2)
library(dplyr)

# Demonstrate bar, step, path, tile, and interval track geometries on one plasmid sequence
seq_df <- plasmid_example_pUC19[, c("seq_id", "length")]
chars <- strsplit(toupper(plasmid_example_pUC19$sequence[1]), "", fixed = TRUE)[[1L]]
starts <- seq.int(1L, length(chars) - 99L, by = 100L)
gc_df <- data.frame(
  seq_id = "pUC19",
  start = starts,
  end = starts + 99L,
  pos = starts + 50L,
  gc_pct = vapply(starts, function(s) 100 * mean(chars[s:(s + 99L)] %in% c("G", "C")), numeric(1)),
  stringsAsFactors = FALSE
) |>
  mutate(gc_class = ifelse(gc_pct >= 52, "GC-rich", "AT-rich"))

interval_df <- flagship_circular_example$references$pUC19$features |>
  filter(type %in% c("CDS", "rep_origin", "promoter"))

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(shape = "band", thickness = 1.6, fill = "#24363A", colour = NA) +
  layout_track("bar_track", side = "positive", order = 1, thickness = 10, gap = 2.5) +
  geom_track_bar(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_df, track = "bar_track", stat = "identity", position = "identity", baseline = 50,
    fill = "#2B7A78", colour = NA, width = 75, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("Bar GC%", limits = c(32, 68), breaks = c(35, 50, 65)), tracks = "bar_track") +
  layout_track("step_track", side = "positive", order = 2, thickness = 9, gap = 2.5) +
  geom_track_step(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_df, track = "step_track",
    colour = "#B84738", linewidth = 0.7, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("Step", limits = c(32, 68), breaks = c(40, 60)), tracks = "step_track") +
  layout_track("path_track", side = "positive", order = 3, thickness = 8, gap = 2.5) +
  geom_track_path(
    aes(seq_id = seq_id, x = pos, y = gc_pct),
    data = gc_df, track = "path_track",
    colour = "#4F5D8A", linewidth = 0.65, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("Path", limits = c(32, 68), breaks = c(40, 60)), tracks = "path_track") +
  layout_track("tile_track", side = "negative", order = 1, thickness = 4.5, gap = 2.5) +
  geom_track_tile(
    aes(seq_id = seq_id, x = pos, y = 0.5, fill = gc_class),
    data = gc_df, track = "tile_track", width = 92, height = 0.85, colour = "#FFFCF5", linewidth = 0.2,
    inherit.aes = FALSE, id = "tile_layer"
  ) +
  scale_for(
    scale_fill_manual(name = "Tile band", values = c("GC-rich" = "#29867A", "AT-rich" = "#E2A93B")),
    layers = "tile_layer"
  ) +
  scale_for(scale_y_continuous("Tile", limits = c(0, 1), breaks = NULL), tracks = "tile_track") +
  layout_track("interval_track", side = "negative", order = 2, thickness = 6.5, gap = 2.5) +
  geom_track_interval(
    aes(seq_id = seq_id, start = start, end = end, fill = type),
    data = interval_df, track = "interval_track",
    colour = "#2C3538", linewidth = 0.25, inherit.aes = FALSE, id = "interval_layer"
  ) +
  scale_for(scale_fill_feature_type(name = "Interval"), layers = "interval_layer") +
  scale_seq_continuous("pUC19 coordinate (bp)", labels = scales::label_comma()) +
  coord_collinear(fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )
