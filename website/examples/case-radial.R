library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

# @section inputs
comparison <- flagship_comparison_example$radial
# Stable entity keys let the selected names follow their own CDS arrows.
genes <- comparison$features |>
  mutate(feature_id = paste(seq_id, start, end, strand, sep = "/"),
    label = mapply(function(x, width) {
      paste(strwrap(x, width = width), collapse = "\n")
    }, anno, if_else(seq_id == "OQ646790.1", 15, 19)))
# @section palette
sequence_colours <- c(
  "MT108731.1" = "#E64B35", "MT118296.1" = "#233E4A",
  "OQ646790.1" = "#269B82", "OR222515.1" = "#D59B17"
)
strand_colours <- c("+" = "#CE1536", "-" = "#346B9D", "." = "#8291A6")

# @section routes
spokes <- comparison$seq_data$seq_id
relationships <- comparison$links |>
  mutate(distance = abs(match(seq_id, spokes) - match(seq_id2, spokes)),
    route_class = if_else(distance %in% c(1, length(spokes) - 1L), "neighbour", "across"))
# @step routes-count data count(relationships, route_class)
# @section names
# Sequence names sit beyond the spoke tips, facing the nearest plot margin.
spoke_angles <- (45 - (seq_along(spokes) - 1) * 360 / length(spokes)) * pi / 180
spokes_on_left <- cos(spoke_angles) < 0
spoke_labels <- function(size, along = 0, normal = character()) {
  groups <- split(seq_along(spokes), interaction(spokes_on_left, spokes %in% normal, drop = TRUE))
  lapply(groups, function(indices) {
    orientation <- if (spokes[indices[1]] %in% normal) "normal" else "horizontal"
    geom_seq_label(aes(seq_id = seq_id, label = seq_id), data = comparison$seq_data[indices, ],
      anchor = "end", leader = "none",
      hjust = if (spokes_on_left[indices[1]]) 1.08 else -0.08, size = size,
      label_layout = label_layout_fixed(orientation = orientation, offset_along = along, offset = 1))
  })
}
overview <- ggchord(comparison$seq_data, aes(seq_id = seq_id, length = length)) +
# @section drawing
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2,
        fill = identity_pct, linetype = route_class),
    data = relationships, curvature = 0.86, bulge = 0.20, avoid = "smooth",
    alpha = 0.48, colour = "#3F695D", linewidth = 0.27) +
  scale_linetype_manual(values = c(neighbour = "solid", across = "dashed"), guide = "none") +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
# @section detail
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes",
    position = position_offset(~ case_when(
      strand == "+" ~ -2.25, strand == "-" ~ 2.25, TRUE ~ 0
    )),
    thickness = 2.25, colour = "#454842",
    linewidth = 0.15) +
  scale_colour_manual(name = "Sequence", values = sequence_colours,
    guide = guide_legend(nrow = 1, order = 2)) +
  scale_fill_identity_pct() +
  scale_for(scale_fill_manual(name = "Strand", values = strand_colours,
    breaks = c("+", "-"),
    guide = guide_legend(nrow = 1, order = 1)), layers = "genes") +
  layout_sequences(orientation = comparison$orientation) +
  coord_spokes(start_angle = -45, inner_radius = 0.27, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 11) +
  theme(plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(), legend.position = "bottom",
    legend.key.width = unit(11.5, "mm"), legend.key.height = unit(7.5, "mm"),
    legend.title = element_text(size = 11.5, face = "bold"),
    legend.text = element_text(size = 10.5), legend.spacing.y = unit(1.7, "mm"),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5),
    plot.margin = margin(10, 14, 10, 14))

# Editorial offsets for this 12 x 10.5 in figure: (right, up) in mm from each
# CDS, in ascending source order. These are not changes to genomic positions.
# Convert each pair to along-spoke and normal distances for the label layout.
placements <- list(
  "MT108731.1" = rbind(c(-13, 7), c(-11, 15), c(-18, 24), c(-6, 12)),
  "MT118296.1" = rbind(c(-12, 9), c(-10, 21), c(-11, 39), c(-15, 65)),
  "OQ646790.1" = rbind(c(1, 21), c(-2, 18), c(-16, 15), c(-37, 0), c(-42, -6)),
  "OR222515.1" = rbind(c(9, 7), c(9, 10), c(19, 21), c(9, 27), c(4, 33), c(-10, -7), c(8, 7))
)
gene_names <- genes |>
  arrange(seq_id, start) |>
  group_by(seq_id) |>
  group_map(function(records, key) {
    a <- spoke_angles[match(key$seq_id, spokes)]
    xy <- placements[[key$seq_id]]
    stopifnot(nrow(records) == nrow(xy))
    lapply(seq_len(nrow(records)), function(i) {
      along <- sum(xy[i, ] * c(cos(a), sin(a)))
      offset <- sum(xy[i, ] * c(-sin(a), cos(a)))
      geom_gene_label(aes(feature_id = feature_id, label = label), data = records[i, ], layer = "genes",
        hjust = as.integer(xy[i, 1] < 0), size = 3.4,
        leader = "elbow", segment_linetype = "auto",
        segment_colour = "#666D64", segment_linewidth = 0.23,
        label_layout = label_layout_fixed(orientation = "horizontal",
          side = if (offset < 0) "negative" else "positive", offset = abs(offset), offset_along = along))
    })
  }, .keep = TRUE)
overview + gene_names +
  spoke_labels(size = 3.7, normal = "MT118296.1", along = c(
    "MT108731.1" = 7, "MT118296.1" = 9.5, "OQ646790.1" = 12, "OR222515.1" = 7)) +
  scale_seq_continuous(name = NULL, minor_breaks = NULL,
    labels = label_comma()) +
  guides(fill = guide_coloursteps(direction = "horizontal", even.steps = FALSE,
    show.limits = TRUE, theme = theme(legend.key.width = unit(145, "mm"), legend.key.height = unit(3.3, "mm")))) +
  theme(legend.box = "vertical") +
  labs(title = "Four genomes, a radial view",
    subtitle = "Original Chord sources; all 20 CDS annotations")
