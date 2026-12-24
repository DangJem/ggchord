library(ggchord)
library(ggplot2)
library(dplyr)

# Bundle dense pairwise links and display horizontal Sankey banks with directional tips
bundled <- bundle_ggchord_links(
  genome_comparison_example$links,
  sequences = genome_comparison_example$sequences,
  bins = 12, min_bundle = 2
)

ggchord(
  genome_comparison_example$sequences,
  aes(seq_id = seq_id, length = length)
) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      fill = n_members
    ),
    data = bundled,
    tip = "to", alpha = 0.56, colour = "#364A50", linewidth = 0.16
  ) +
  scale_fill_gradient(name = "Bundled hits", low = "#C8E0DA", high = "#136C66") +
  geom_seq(aes(colour = seq_id), linewidth = 1.6) +
  scale_colour_sequence(name = "Sequence") +
  geom_seq_label(
    aes(label = seq_id),
    size = 2.8, fontface = "bold",
    label_layout = label_fixed(side = "positive", offset = 3.5, orientation = "horizontal")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_sankey(axis = "x", column_gap = 34, row_gap = 6, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
