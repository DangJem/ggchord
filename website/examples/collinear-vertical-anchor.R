library(ggchord)
library(ggplot2)
library(dplyr)

# Plot four genomes vertically along the y axis with curved non-adjacent ribbons
comparison <- flagship_comparison_example$collinear

ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
  layout_sequences(orientation = c("MT118296.1" = -1)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = comparison$adjacent_links,
    curvature = 0.25, alpha = 0.48, colour = NA
  ) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(name = "Sequence") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = comparison$features,
    fill = "#445A64", colour = NA, thickness = 1.8,
    position = position_offset(1.6)
  ) +
  annotation_seq_end_line(ends = "both", length = 2.6, colour = "#55686E", linewidth = 0.45) +
  annotation_seq_end_label(
    ends = "both", labels = c(start = "5'", end = "3'"),
    gap = 2.2, size = 2.8, colour = "#506466"
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start", size = 3.0, fontface = "bold",
    label_layout = label_fixed(orientation = "horizontal", offset_along = -6.5, offset = 0)
  ) +
  scale_seq_continuous(guide = "none") +
  coord_collinear(axis = "y", align = "center", row_gap = 22, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
