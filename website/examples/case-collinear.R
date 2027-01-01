library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

# @section inputs
comparison <- flagship_comparison_example$collinear
# Stable entity keys let the selected names follow their own CDS arrows.
genes <- comparison$features |>
  mutate(feature_id = paste(seq_id, start, end, strand, sep = "/"))
labels <- genes |>
  arrange(seq_id, start) |>
  group_by(seq_id) |>
  mutate(label_side = if_else(row_number() %% 2L == 1L, "positive", "negative")) |>
  ungroup()
# @section palette
sequence_colours <- c(
  "MT108731.1" = "#E64B35", "MT118296.1" = "#233E4A",
  "OQ646790.1" = "#269B82", "OR222515.1" = "#D59B17"
)
strand_colours <- c("+" = "#CE1536", "-" = "#346B9D", "." = "#8291A6")

# @section routes
cross_ribbons <- lapply(seq_len(nrow(comparison$cross_links)), function(i) {
  record <- comparison$cross_links[i, ]
  order <- match(c(record$seq_id, record$seq_id2), comparison$seq_data$seq_id)
  bulge <- 0.07 + 0.045 * abs(diff(order)) + 0.025 * (min(order) - 1)
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = record, bulge = bulge, avoid = "smooth",
    alpha = 0.33, colour = "#496B5D", linewidth = 0.33, linetype = "dashed")
})
# @step routes-count data c(adjacent = nrow(comparison$adjacent_links), crossing = length(cross_ribbons))
# @section overview
overview <- ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
# @section drawing
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = comparison$adjacent_links, avoid = "smooth",
    alpha = 0.50) +
  cross_ribbons +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
# @section detail
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes",
    position = position_offset(~ case_when(
      strand == "+" ~ 2.2, strand == "-" ~ -2.2, TRUE ~ 0
    )),
    thickness = 2.2, colour = "#454842",
    linewidth = 0.15) +
  scale_colour_manual(name = "Sequence", values = sequence_colours,
    guide = guide_legend(nrow = 1, order = 2)) +
  scale_fill_identity_pct() +
  scale_for(scale_fill_manual(name = "Strand", values = strand_colours,
    breaks = c("+", "-"),
    guide = guide_legend(nrow = 1, order = 1)), layers = "genes") +
  layout_sequences(gap = 41) +
  coord_collinear(align = "center", fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 11) +
  theme(plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(), legend.position = "bottom",
    legend.box.spacing = unit(2.5, "mm"),
    legend.key.width = unit(11.5, "mm"), legend.key.height = unit(7.5, "mm"),
    legend.title = element_text(size = 11.5, face = "bold"),
    legend.text = element_text(size = 10.5),
    plot.title = element_text(face = "bold", size = 17),
    plot.margin = margin(10, 14, 10, 14))

# Keep adjacent names and source coordinates readable on each of the four rows.
gene_names <- lapply(c("positive", "negative"), function(side) {
  geom_gene_label(aes(feature_id = feature_id, label = anno), data = filter(labels, label_side == side),
    layer = "genes", segment_colour = "#767A73", segment_linewidth = 0.18,
    label_layout = label_layout_repel(arrangement = "local", orientation = "horizontal",
      side = side, offset = 7, padding = 1.2, fit = "wrap_shrink", min_text_size = 2.7,
      wrap = 23, max_lines = 3), size = 3.35)
})
overview + gene_names +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1,
    label_layout = label_layout_fixed(orientation = "horizontal", offset_along = -1.2, offset = 0),
    size = 3.7) +
  annotation_seq_scalebar(length = 10000) +
  scale_seq_continuous(name = NULL, minor_breaks = NULL,
    labels = label_comma(), guide = guide_seq_axis(side = "negative")) +
  guides(fill = guide_coloursteps(position = "left", direction = "vertical",
    even.steps = FALSE, show.limits = TRUE,
    theme = theme(legend.key.height = unit(138, "mm"), legend.key.width = unit(3.6, "mm")))) +
  labs(title = "Sequence architecture, across four genomes",
    subtitle = "Selected labelled CDS · strand-separated arrows · routed cross-row comparisons")
