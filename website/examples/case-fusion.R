library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

# @section inputs
study <- flagship_fusion_example
# @section theme
paper <- "#FFFCF5"
sequence_colours <- c(
  "MT108731.1" = "#E64B35", "MT118296.1" = "#233E4A",
  "OQ646790.1" = "#269B82", "OR222515.1" = "#D59B17"
)
strand_colours <- c("+" = "#CE1536", "-" = "#346B9D")
detail_border <- element_rect(fill = NA, colour = "#927DA2", linewidth = 0.35)
panel_theme <- theme_ggchord_publication() +
  theme(plot.background = element_rect(fill = paper, colour = NA),
    panel.background = element_blank(), legend.position = "bottom",
    legend.title = element_text(size = 11.5, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.spacing.x = unit(2.5, "mm"),
    legend.key.spacing.y = unit(0.8, "mm"),
    legend.margin = margin(3, 4, 3, 4),
    plot.title.position = "plot", plot.title = element_text(face = "bold", size = 16, hjust = 0),
    plot.subtitle = element_text(size = 10, colour = "#52646A"),
    plot.margin = margin(4, 5, 4, 5))

# Each panel uses the original source coordinates, including the windowed detail.
relationship_view <- function(sequences, links, genes) {
  ggchord(sequences, aes(seq_id = seq_id, length = length)) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          strand = strand, strand2 = strand2, fill = identity_pct),
      data = links, alpha = 0.42,
      linewidth = 0.22, colour = "#516960", curvature = 0.55, avoid = "smooth") +
    # Collect all categories from each mapped guide, including in subset panels.
    geom_seq_arrow(aes(colour = seq_id), linewidth = 1,
      show.legend = c(colour = TRUE, fill = FALSE),
      arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    geom_gene(
      aes(seq_id = seq_id, start = start, end = end, strand = strand,
          feature_id = feature_id, fill = strand, position_offset = case_when(
        strand == "+" ~ 1.3, strand == "-" ~ -1.3, TRUE ~ 0
      )),
      data = genes, id = "genes", position = position_offset(), thickness = 1.55, linewidth = 0.17,
      show.legend = c(fill = TRUE, colour = FALSE)) +
    scale_colour_manual(name = "Sequence", values = sequence_colours,
      limits = names(sequence_colours), drop = FALSE, guide = guide_legend(nrow = 2, order = 2)) +
    scale_fill_identity_pct() +
    scale_for(scale_fill_manual(name = "Strand", values = strand_colours,
      limits = names(strand_colours), drop = FALSE, guide = guide_legend(nrow = 1, order = 1,
        override.aes = list(strand = c("+", "-")),
        theme = theme(legend.key.width = unit(9.5, "mm"), legend.key.height = unit(7.6, "mm")))),
      layers = "genes") +
    panel_theme +
    # The shared Identity ruler fits its labels without scaling to the full canvas.
    render_policy(mode = "fixed")
}
overview <- relationship_view(study$seq_data, study$links, study$features)
seq_names <- function(offset = 3) geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1, size = 3.25,
  label_layout = label_fixed(orientation = "horizontal", offset_along = -5, side = "negative", offset = offset))
chord <- overview +
  geom_seq_label(aes(label = seq_id), size = 3.3,
    label_layout = label_fixed(orientation = "tangent", offset = 10)) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(orientation = study$orientation) +
  coord_chord(start_angle = 27, angular_gap = 7, fit = "labels") +
  labs(title = "A  |  Chord", subtitle = "6 HSPs; CDS on four genomes")
include_endpoints <- function(breaks) {
  function(limits) {
    inner <- breaks(limits)
    sort(unique(c(limits, inner[inner > limits[1] & inner < limits[2]])))
  }
}
overview_axis <- scale_seq_continuous(name = NULL, breaks = include_endpoints(breaks_width(25000)),
  labels = label_comma(), minor_breaks = NULL, guide = guide_seq_axis(side = "negative"))
# The third tip sits just inside a long ribbon. Label it beyond the arc.
spoke_names <- function(rows, along) {
  geom_seq_label(aes(seq_id = seq_id, label = seq_id), data = slice(study$seq_data, rows),
    anchor = "end", size = 3.25,
    label_layout = label_fixed(orientation = "normal", offset = 0, offset_along = along))
}
radial <- overview +
  spoke_names(c(1, 2, 4), 5) +
  spoke_names(3, 11) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(orientation = study$orientation) +
  coord_spokes(start_angle = 45, inner_radius = 0.16, fit = "labels") +
  theme(plot.title = element_text(hjust = 1), plot.subtitle = element_text(hjust = 1)) +
  labs(title = "C  |  Radial", subtitle = "Shared intervals; A / D")

# @section detail
windows <- study$windows |> mutate(instance_id = seq_id)
detail_genes <- study$features |>
  semi_join(windows, by = join_by(seq_id, start <= end, end >= start))
# Label the longest visible CDS on each row and the CDS enlarged in F.
longest_visible <- detail_genes |>
  inner_join(windows, by = "seq_id", suffix = c("", ".window")) |>
  mutate(visible_bp = pmin(end, end.window) - pmax(start, start.window) + 1) |>
  arrange(seq_id, desc(visible_bp), start) |>
  group_by(seq_id) |>
  slice_head(n = 1) |>
  ungroup()
detail_label <- function(features, side, hjust = 0) {
  geom_gene_label(aes(feature_id = feature_id, label = anno), data = features,
    layer = "genes", size = 2.9, hjust = hjust, segment_colour = "#70766B",
    segment_linewidth = 0.18,
    label_layout = label_repel(arrangement = "local", side = side,
      orientation = "horizontal", offset = 6, padding = 1.2,
      fit = "wrap", wrap = 19, max_lines = 3))
}
linked_gene <- semi_join(detail_genes, study$base_cds, by = c("seq_id", "feature_id"))
detail_labels <- list(
  detail_label(anti_join(longest_visible, linked_gene, by = c("seq_id", "feature_id")), "positive", hjust = 1),
  detail_label(linked_gene, "positive", hjust = 0)
)

cells <- study$base_cells

areas <- tribble(
  ~panel,     ~xmin, ~xmax, ~ymin, ~ymax,
  "chord",    0.01,  0.405, 0.589, 0.99,
  "sankey",   0.41,  0.99,  0.70,  0.99,
  "radial",   0.01,  0.405, 0.154, 0.58,
  "center",   0.41,  0.99,  0.405, 0.69,
  "zoom",     0.43,  0.99,  0.17,  0.395,
  "bases",    0.025, 0.98,  0.005, 0.126
)
# @section connections
connections <- bind_rows(
  mutate(study$relation_ab, panel_path = "chord", panel_path2 = "sankey",
    instance_id2 = paste0("right:", seq_id2)),
  mutate(study$relation_ac, panel_path = "chord", panel_path2 = "radial"),
  mutate(study$relation_cd, panel_path = "radial", panel_path2 = "center")
)
# @step panel-pairs data count(connections, panel_path, panel_path2)
# @section sankey
sankey <- overview +
  # Put the two sets of names outside the ribbon channel.
  lapply(c("left", "right"), function(column) {
    rows <- study$seq_data |> mutate(instance_id = paste(column, seq_id, sep = ":"))
    geom_seq_label(aes(seq_id = seq_id, instance_id = instance_id, label = seq_id), data = rows, size = 3.1,
      label_layout = label_fixed(orientation = "horizontal",
        side = if (column == "left") "positive" else "negative", offset = 6))
  }) +
  scale_seq_continuous(guide = "none") +
  layout_sequences(orientation = study$orientation) +
  coord_sankey(axis = "x", column_gap = 44, row_gap = 5, fit = "labels", clip = "off") +
  labs(title = "B  |  Horizontal Sankey", subtitle = "Query and subject copies of the four genomes")

# @section drawing
linear <- overview + seq_names() + overview_axis +
  layout_sequences(orientation = study$orientation) +
  coord_collinear(row_gap = 18, align = "center", fit = "labels", clip = "off") +
  labs(title = "D  |  Collinear", subtitle = "Four full-length rows; two source windows enlarged in E")

# @section assembly
draw_fusion <- function(panel_layout = areas, linear_view = linear, sankey_view = sankey,
                        zoom_gap = 36, zoom_top = 0.26, zoom_axis_offset = 2.2,
                        residue_size = 5.4, legend_title = "Correspondence") {
# @section zoom
  zoom <- relationship_view(study$context_sequences, study$selected, detail_genes) +
    seq_names(offset = 0) +
    detail_labels +
    layout_sequences(windows = windows) +
    coord_collinear(row_gap = zoom_gap, align = "center", ylim = c(-0.92, zoom_top), fit = "labels", clip = "off") +
    scale_seq_continuous(name = NULL, coordinates = "source",
      breaks = include_endpoints(breaks_width(4000, offset = 2000)), labels = label_comma(),
      minor_breaks = NULL, guide = guide_seq_axis(side = "negative")) +
    theme(panel.border = detail_border,
      ggchord.axis.text.offset = unit(zoom_axis_offset, "mm"),
      plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5)) +
    labs(title = "E  |  Local zoom", subtitle = "Source windows + 800 bp flanks")

  # Fixed aspect keeps the bordered cells square. The source ruler shares their frame.
  bases <- ggchord(
    cells,
    aes(seq_id = seq_id, row_id = row_id, column = column, pos = pos,
        letter = letter, alphabet = alphabet, alignment_id = alignment_id)
  ) +
    geom_grid(aes(fill = letter), size = residue_size, fontface = "bold",
      cell_colour = "#64566F", cell_linewidth = 0.24,
      overflow = "error", show.legend = FALSE) +
    scale_fill_residue("DNA", guide = "none") +
    scale_seq_discrete(labels = function(col) comma(cells$pos[match(col, cells$column)], accuracy = 1)) +
    scale_y_discrete(labels = function(row) rep("DNA", length(row))) +
    coord_grid(expand = FALSE) +
    labs(title = "F  |  Nucleotide detail", x = "Source position (bp)", y = NULL,
      subtitle = paste0(study$base_cds$seq_id, " / ", study$base_cds$feature_id,
        "  |  first 60 coding bases (", study$base_cds$strand, ")  |  ",
        study$base_start, "-", study$base_end, " bp")) +
    theme_minimal(base_size = 10) +
    theme(axis.text = element_text(size = 8, colour = "#25363B"),
      axis.title.x = element_text(size = 9, margin = margin(t = 2)),
      axis.ticks.x = element_line(colour = "#657177", linewidth = 0.22),
      axis.ticks.length = unit(1, "mm"), panel.grid = element_blank(),
      panel.border = detail_border,
      plot.background = element_rect(fill = paper, colour = NA),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, colour = "#52646A", hjust = 0.5),
      plot.margin = margin(3, 5, 3, 5))

  views <- list(chord = chord, sankey = sankey_view, radial = radial,
                center = linear_view, zoom = zoom, bases = bases)
  ggchord_fusion(views, guides = "collect") +
    layout_fusion(panel_layout) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          panel_path = panel_path, panel_path2 = panel_path2,
          instance_id2 = instance_id2, fill = relation),
      data = filter(connections, relation == "A - B"),
      curvature = 0.09, alpha = 0.30, colour = "#536571", linewidth = 0.22) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          panel_path = panel_path, panel_path2 = panel_path2,
          fill = relation),
      data = filter(connections, relation != "A - B"),
      curvature = 0.20, alpha = 0.46, colour = "#536571", linewidth = 0.22) +
    scale_fill_manual(name = legend_title,
      values = c("A - B" = "#527FB8", "A - C" = "#CE9741", "C - D" = "#9064AC")) +
    fusion_magnify_manual(from = "center", to = "zoom", region = study$windows, colour = "#725094",
      fill = NA, alpha = 0.62, linewidth = 0.30, connector = "border") +
    fusion_magnify_manual(from = "zoom", to = "bases", region = filter(study$focus_regions, detail_panel == "bases"),
      colour = "#725094", fill = NA, alpha = 0.62, linewidth = 0.30, connector = "border") +
    theme(legend.position = "bottom", legend.title = element_text(size = 11.5, face = "bold"),
      legend.text = element_text(size = 10),
      legend.key.spacing.x = unit(2.5, "mm"), legend.margin = margin(3, 4, 3, 4),
      plot.background = element_rect(fill = paper, colour = NA),
      plot.margin = margin(8, 12, 8, 12),
      plot.title = element_text(face = "bold", size = 22),
      plot.subtitle = element_text(size = 11, colour = "#52646A"),
      plot.caption = element_text(size = 9.5, colour = "#52646A", hjust = 0, margin = margin(t = 4)))
}

draw_fusion() +
  labs(title = "One dataset, six linked views",
    subtitle = paste(nrow(study$links), "observed HSPs and", nrow(study$features), "source CDS across four genomes"),
    caption = "Coloured ribbons: observed HSPs. Source windows connect D to E; the selected CDS bases connect E to F.")
