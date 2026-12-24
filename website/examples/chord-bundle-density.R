library(ggchord)
library(ggplot2)
library(dplyr)

# Suggest an order and display orientation that reduces chord crossings
suggestion <- suggest_sequence_layout(
  genome_comparison_example$sequences,
  genome_comparison_example$links
)

ggchord(
  genome_comparison_example$sequences,
  aes(seq_id = seq_id, length = length)
) +
  layout_sequences(
    order = suggestion$order,
    orientation = suggestion$orientation
  ) +
  stat_link_bundle(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = after_stat(n_members)
    ),
    data = genome_comparison_example$links,
    bins = 16, min_bundle = 2, alpha = 0.62, colour = "#2F4852", linewidth = 0.16,
    id = "bundles"
  ) +
  scale_for(
    scale_fill_gradient(name = "Bundled hits", low = "#C7E0DC", high = "#136C66"),
    layers = "bundles"
  ) +
  stat_link_density(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      alpha = after_stat(density)
    ),
    data = genome_comparison_example$links,
    bins = 28, normalization = "pair_max",
    fill = "#C96A42", colour = NA, show.legend = TRUE, id = "density_layer"
  ) +
  scale_alpha_continuous(name = "Relative density", range = c(0.12, 0.55)) +
  geom_seq(shape = "band", thickness = 1.6, fill = "#2F4852", colour = NA) +
  geom_seq_label(
    aes(label = seq_id),
    size = 3.0, fontface = "bold",
    label_layout = label_fixed(side = "positive", offset = 5.5, orientation = "tangent")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_chord(angular_gap = 12, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
