library(ggchord)
library(ggplot2)
library(dplyr)

# Place three views with asymmetric custom layout_fusion() rectangles and source links
comparison <- flagship_comparison_example$chord

p_overview <- ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
  layout_sequences(orientation = comparison$orientation) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = comparison$links, alpha = 0.45, colour = NA
  ) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(guide = "none") +
  geom_seq_label(
    aes(label = seq_id), size = 2.7,
    label_layout = label_fixed(side = "positive", offset = 4, orientation = "tangent")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_chord(angular_gap = 14, fit = "labels", clip = "off") +
  labs(title = "A. Global chord overview") +
  theme_ggchord_publication(base_size = 9.5) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )

p_zoom <- ggchord(
  filter(comparison$seq_data, seq_id %in% c("MT108731.1", "MT118296.1")),
  aes(seq_id = seq_id, length = length)
) +
  layout_sequences(
    windows = data.frame(
      instance_id = c("MT108731.1", "MT118296.1"),
      seq_id = c("MT108731.1", "MT118296.1"),
      start = c(11000, 11000),
      end = c(21000, 21000),
      stringsAsFactors = FALSE
    )
  ) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = filter(comparison$links, seq_id == "MT108731.1", seq_id2 == "MT118296.1"),
    alpha = 0.5, colour = NA
  ) +
  scale_fill_identity_pct(guide = "none") +
  geom_seq(aes(colour = seq_id), linewidth = 1.3) +
  scale_colour_sequence(guide = "none") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = filter(comparison$features, seq_id %in% c("MT108731.1", "MT118296.1")),
    thickness = 2.2, position = position_offset(1.8), id = "zoom_genes"
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "zoom_genes") +
  geom_seq_label(
    aes(label = seq_id), anchor = "start", hjust = 1, size = 2.7,
    label_layout = label_fixed(orientation = "horizontal", offset_along = -1.5, offset = 0)
  ) +
  coord_collinear(row_gap = 14, fit = "labels", clip = "off") +
  labs(title = "B. Focused collinear locus (11–21 kb)") +
  theme_ggchord_publication(base_size = 9.5) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )

custom_areas <- data.frame(
  panel = c("overview", "zoom"),
  xmin = c(0.00, 0.47),
  xmax = c(0.43, 1.00),
  ymin = c(0.02, 0.14),
  ymax = c(0.98, 0.86)
)

link_bridge <- data.frame(
  panel = "overview", seq_id = "MT108731.1", start = 11000, end = 21000,
  panel2 = "zoom", seq_id2 = "MT108731.1", start2 = 11000, end2 = 21000
)

ggchord_fusion(
  panels = list(overview = p_overview, zoom = p_zoom),
  layout = layout_fusion(custom_areas),
  guides = "collect"
) +
  geom_link_ribbon(
    aes(
      panel_path = panel, seq_id = seq_id, start = start, end = end,
      panel_path2 = panel2, seq_id2 = seq_id2, start2 = start2, end2 = end2
    ),
    data = link_bridge, fill = "#C84B3B", colour = "#8F3226", alpha = 0.22, linewidth = 0.4
  )
