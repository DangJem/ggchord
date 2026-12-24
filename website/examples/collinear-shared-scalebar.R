library(ggchord)
library(ggplot2)
library(dplyr)

# Align all rows at position 1 to share one global ruler, scalebar, and break markers
comparison <- flagship_comparison_example$collinear

breaks_df <- data.frame(
  seq_id = c("MT108731.1", "OR222515.1"),
  pos = c(6000, 22000),
  stringsAsFactors = FALSE
)

ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = comparison$adjacent_links,
    alpha = 0.48, colour = NA
  ) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq(shape = "band", thickness = 1.6, fill = "#2F4852", colour = NA) +
  geom_seq_break(
    aes(seq_id = seq_id, pos = pos),
    data = breaks_df, shape = "zigzag", size = 3.0, colour = "#B84738",
    inherit.aes = FALSE
  ) +
  geom_seq_label(
    aes(label = seq_id),
    anchor = "start", hjust = 1, size = 3.0, fontface = "bold",
    label_layout = label_fixed(orientation = "horizontal", offset_along = -2.0, offset = 0)
  ) +
  annotation_seq_scalebar(
    length = 5000, label = "5 kb", location = "bottomright",
    colour = "#24363A", text_size = 3.0
  ) +
  scale_seq_continuous(
    name = "Anchored coordinate (bp)",
    labels = scales::label_comma(),
    guide = guide_seq_axis(placement = "shared")
  ) +
  coord_collinear(
    align = "start",
    row_gap = 15, fit = "labels", clip = "off"
  ) +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )
