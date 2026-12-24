library(ggchord)
library(ggplot2)
library(dplyr)

# Annotate only the left (query) Sankey bank with genes and only the right bank with sequence labels
comparison <- flagship_comparison_example$sankey

left_genes <- comparison$features |>
  mutate(instance_id = paste0("left:", seq_id))

right_labels <- comparison$seq_data |>
  mutate(instance_id = paste0("right:", seq_id))

ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = comparison$adjacent_links,
    alpha = 0.45, colour = NA, id = "ribbons"
  ) +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "ribbons") +
  geom_seq(aes(colour = seq_id), linewidth = 1.4) +
  scale_colour_sequence(name = "Sequence") +
  geom_gene(
    aes(
      seq_id = seq_id, instance_id = instance_id,
      start = start, end = end, strand = strand, fill = strand
    ),
    data = left_genes, thickness = 2.0, colour = "#3A4246", linewidth = 0.16,
    position = position_offset(-2.0), id = "left_genes"
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "left_genes") +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = seq_id),
    data = right_labels, size = 3.0, fontface = "bold", hjust = 0,
    label_layout = label_fixed(side = "positive", offset = 3.5, orientation = "horizontal")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_sankey(column_gap = 52, row_gap = 6, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
