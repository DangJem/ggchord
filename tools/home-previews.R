# Source tools/site-flagships.R first. The preview uses each case's original observation layers.
home_paper <- "#FFFCF5"
home_theme <- theme(
  legend.position = "none", plot.margin = margin(9, 10, 9, 10),
  plot.background = element_rect(fill = home_paper, colour = NA),
  panel.background = element_blank()
)
home_relationship <- function(view, names_layer) {
  flagship_cases[[view]]$overview + names_layer + scale_seq_continuous(guide = "none") + home_theme
}
home_chord <- home_relationship("chord",
  flagship_cases$chord$sequence_labels(size = 3.75, offset = 12)) +
  coord_chord(
    start_angle = -40, fit = "manual", xlim = c(-1.43, 1.20), ylim = c(-1.46, 1.14),
    curvature = setNames(c(0, 1, -0.65, 0.75), names(flagship_cases$chord$sequence_colours)),
    radius = setNames(c(1.08, 0.82, 1.18, 1.02), names(flagship_cases$chord$sequence_colours))
  )
home_collinear <- home_relationship("collinear",
  geom_seq_label(aes(label = seq_id), anchor = "start", size = 3.45, hjust = 1,
    label_layout = label_layout_fixed(orientation = "horizontal", offset_along = -1.2, offset = 0))) +
  layout_sequences(gap = 16) +
  coord_collinear(align = "center", xlim = c(-2.18, 1.50), fit = "labels", clip = "off")
home_radial <- home_relationship("radial", flagship_cases$radial$spoke_labels(size = 3.55)) +
  coord_spokes(start_angle = -45, inner_radius = 0.27, fit = "manual",
    xlim = c(-3.10, 2.85), ylim = c(-2.85, 2.75), clip = "off")
home_sankey <- home_relationship("sankey",
  flagship_cases$sankey$sequence_labels(size = 3.35)) +
  layout_sequences(gap = 5) +
  coord_sankey(column_gap = 58, fit = "labels", clip = "off") +
  theme(plot.margin = margin(13, 10, 12, 10))
home_circular <- flagship_cases$circular$map
home_circular_rings <- flagship_cases[["circular-rings"]]$ring_overview +
  labs(title = NULL, subtitle = NULL) +
  home_theme +
  theme(plot.margin = margin(4, 4, 4, 4))
home_grid <- flagship_cases$grid$grid_overview +
  labs(title = NULL, subtitle = NULL, x = NULL) +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = home_paper, colour = NA),
    panel.background = element_blank(),
    axis.text.y = element_text(size = 7.4),
    axis.text.x = element_text(size = 7.4),
    plot.margin = margin(4, 6, 4, 4)
  )
home_dotplot <- with(flagship_cases$dotplot, {
  matrix_plot(point_size = 0.34) +
    guides(colour = guide_coloursteps(direction = "horizontal", order = 1,
      even.steps = FALSE, show.limits = TRUE,
      theme = theme(legend.key.width = grid::unit(105, "mm"),
        legend.key.height = grid::unit(2.8, "mm")))) +
    scale_x_continuous("Query sequence", breaks = centres, labels = sequences$seq_id,
      guide = guide_axis(n.dodge = 2)) +
    scale_y_continuous("Subject sequence", breaks = centres, labels = sequences$seq_id) +
    theme(axis.text = element_text(size = 8.5), axis.title = element_text(size = 10),
      axis.text.y.left = element_text(size = 8.5, face = "plain"),
      legend.title = element_text(size = 8.5), legend.text = element_text(size = 8),
      legend.spacing.x = grid::unit(1, "mm"), legend.key.width = grid::unit(3, "mm"))
})
home_fusion <- with(flagship_cases$fusion, {
  compact_areas <- areas
  compact_areas$ymin[compact_areas$panel == "chord"] <- 0.60
  compact_areas$ymax[compact_areas$panel == "radial"] <- 0.58
  compact_areas$ymin[compact_areas$panel == "zoom"] <- 0.16
  compact_areas$ymax[compact_areas$panel == "bases"] <- 0.145
  compact_linear <- linear +
    layout_sequences(orientation = study$orientation, gap = 12) +
    coord_collinear(align = "center", fit = "manual", clip = "off",
      xlim = c(-1.73, 1.31), ylim = c(-0.85, 0.10))
  compact_sankey <- sankey +
    layout_sequences(orientation = study$orientation, gap = 8) +
    coord_sankey(axis = "x", column_gap = 18, fit = "labels", clip = "off")
  draw_fusion(panel_layout = compact_areas, linear_view = compact_linear, sankey_view = compact_sankey,
    zoom_gap = 18, zoom_top = 0.48, zoom_axis_offset = 0.8, residue_size = 4.15,
    legend_title = "Links")
})
home_fusion_tracks <- flagship_cases[["fusion-tracks"]]$fusion_tracks_overview +
  labs(title = NULL, subtitle = NULL, caption = NULL) +
  theme(plot.margin = margin(4, 6, 4, 6))
