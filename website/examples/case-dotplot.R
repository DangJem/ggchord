library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
observed <- flagship_dotplot_example
sequences <- observed$seq_data
matches <- find_kmer_matches(
  genome_comparison_example$sequences, k = 9, strand = "forward"
)
bin_width <- 1000L
bins <- matches |>
  count(seq_id, seq_id2, qbin = (pos - 1) %/% bin_width,
    sbin = (pos2 - 1) %/% bin_width, name = "starts") |>
  mutate(density = cut(starts, c(0, 5, 10, 20, 50, Inf),
    labels = c("1–5", "6–10", "11–20", "21–50", "51+")))

# @section axes
first <- c(1, head(cumsum(sequences$length + observed$axis_gap), -1) + 1)
last <- first + sequences$length - 1
centres <- (first + last) / 2
bin_centre <- function(id, bin) {
  index <- match(id, sequences$seq_id)
  left <- first[index] + bin * bin_width
  right <- pmin(left + bin_width - 1, last[index])
  (left + right) / 2
}
density_marks <- bins |>
  mutate(x = bin_centre(seq_id, qbin), y = bin_centre(seq_id2, sbin))
position_breaks <- as.vector(rbind(first, last))
position_labels <- as.vector(rbind("1", scales::label_comma()(sequences$length)))

# @section overview
paper <- "#FFFCF5"
matrix_plot <- function(point_size) ggchord(sequences, aes(seq_id = seq_id, length = length)) +
# @section drawing
  geom_point(aes(x, y, fill = density), data = density_marks, inherit.aes = FALSE,
    shape = 21, stroke = 0, size = point_size, alpha = 0.88) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2,
        colour = identity_pct, linewidth = alignment_length),
    data = observed$links, alpha = 0.95) +
# @section detail
  scale_fill_manual("Pairs per 1 kb × 1 kb bin", values = c(
    "1–5" = "#BCD2CB", "6–10" = "#90B8B2", "11–20" = "#60969D",
    "21–50" = "#347180", "51+" = "#104A60"),
    guide = guide_legend(nrow = 1, order = 3,
      override.aes = list(shape = 21, size = 3.2, stroke = 0, alpha = 1))) +
  scale_colour_stepsn(
    name = "Identity (%)", colours = pal_identity_pct_binned(), limits = c(0, 100),
    breaks = c(0, 50, 80, 90, 95, 100),
    guide = guide_coloursteps(direction = "horizontal", order = 1,
      even.steps = FALSE, show.limits = TRUE,
      theme = theme(legend.key.width = grid::unit(170, "mm"),
        legend.key.height = grid::unit(3.3, "mm")))
  ) +
  scale_linewidth_continuous(
    name = "HSP length (bp)", range = c(0.72, 1.65),
    breaks = c(1000, 10000, 40000, 80000), labels = scales::label_comma(),
    guide = guide_legend(nrow = 1, order = 2, override.aes = list(colour = "#465F58"),
      theme = theme(legend.key.width = grid::unit(12, "mm")))
  ) +
  layout_dotplot(x_order = sequences$seq_id, y_order = sequences$seq_id,
    x_gap = observed$axis_gap, y_gap = observed$axis_gap) +
  coord_dotplot() +
  theme_ggchord_publication(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "bottom", legend.box = "vertical", legend.box.just = "center",
    legend.title = element_text(size = 11, face = "bold"), legend.text = element_text(size = 10),
    legend.title.position = "left", legend.box.spacing = grid::unit(2, "mm"),
    legend.spacing.y = grid::unit(1.6, "mm"),
    plot.background = element_rect(fill = paper, colour = NA),
    panel.background = element_rect(fill = paper, colour = NA),
    legend.background = element_rect(fill = paper, colour = NA),
    legend.key = element_rect(fill = paper, colour = NA),
    plot.title.position = "panel", plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 11.5, colour = "#58615B", margin = margin(b = 8)),
    axis.text.x.top = element_text(size = 11, face = "bold", margin = margin(b = 5)),
    axis.text.y.left = element_text(size = 11, face = "bold", margin = margin(r = 5)))

# @section labels
overview <- matrix_plot(point_size = 0.83)
counts <- observed$cell_labels
# @step pair-count data subset(counts, seq_id %in% c("MT108731.1", "MT118296.1") & seq_id2 %in% c("MT108731.1", "MT118296.1"), select = c(seq_id, seq_id2, dots, HSP))
overview +
  scale_x_continuous("Query position (bp)", breaks = position_breaks, labels = position_labels,
    guide = guide_axis(n.dodge = 2),
    sec.axis = dup_axis(name = NULL, breaks = centres, labels = sequences$seq_id)) +
  scale_y_continuous("Subject sequence", breaks = centres, labels = sequences$seq_id,
    sec.axis = dup_axis(name = "Subject position (bp)", breaks = position_breaks,
      labels = position_labels, guide = guide_axis(check.overlap = TRUE))) +
  geom_label(aes(x = x, y = y, label = scales::comma(dots)), data = counts,
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, label.padding = grid::unit(0.09, "lines"),
    linewidth = 0, fill = paper, colour = "#384840", fontface = "bold") +
  labs(title = "Four-reference sequence dot plot",
    subtitle = "Forward 9-mer pairs per 1 kb × 1 kb bin · Numbers count all pairs · Lines show BLASTN alignments")
