library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
observed <- flagship_dotplot_example
sequences <- observed$seq_data
matches <- observed$word_matches |>
  mutate(qbin = (qpos - 1L) %/% 1000L, sbin = (spos - 1L) %/% 1000L) |>
  add_count(qaccver, saccver, qbin, sbin, name = "nearby") |>
  mutate(density = cut(nearby, c(0, 1, 4, 9, Inf),
    labels = c("1", "2–4", "5–9", "10+")))

# @section axes
first <- c(1, head(cumsum(sequences$length + observed$axis_gap), -1) + 1)
last <- first + sequences$length - 1
centres <- (first + last) / 2
position_breaks <- as.vector(rbind(first, last))
position_labels <- as.vector(rbind("1", scales::label_comma()(sequences$length)))

# @section overview
paper <- "#FFFCF5"
matrix_plot <- function(point_size) ggchord(sequences) +
# @section drawing
  geom_dotplot_point(aes(fill = density), data = matches,
    shape = 21, stroke = 0, size = point_size, alpha = 0.88) +
  geom_dotplot_segment(aes(colour = pident, linewidth = length),
    data = observed$links, alpha = 0.95) +
# @section detail
  scale_fill_manual("Dots per 1 kb × 1 kb cell", values = c(
    "1" = "#A1BFB4", "2–4" = "#6997A0", "5–9" = "#3C7982", "10+" = "#104A60"),
    guide = guide_legend(nrow = 1, order = 3,
      override.aes = list(shape = 21, size = 3.2, stroke = 0, alpha = 1))) +
  scale_colour_stepsn(
    name = "Identity (%)", colours = pal_pident(), limits = c(0, 100),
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
  layout_dotplot(x_order = sequences$accver, y_order = sequences$accver,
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
overview <- matrix_plot(point_size = 0.66)
counts <- observed$cell_labels
# @step pair-count data subset(counts, qaccver %in% c("MT108731.1", "MT118296.1") & saccver %in% c("MT108731.1", "MT118296.1"), select = c(qaccver, saccver, dots, HSP))
overview +
  scale_x_continuous("Query position (bp)", breaks = position_breaks, labels = position_labels,
    guide = guide_axis(n.dodge = 2),
    sec.axis = dup_axis(name = NULL, breaks = centres, labels = sequences$accver)) +
  scale_y_continuous("Subject sequence", breaks = centres, labels = sequences$accver,
    sec.axis = dup_axis(name = "Subject position (bp)", breaks = position_breaks,
      labels = position_labels, guide = guide_axis(check.overlap = TRUE))) +
  geom_label(aes(x = x, y = y, label = scales::comma(dots)), data = counts,
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.8, label.padding = grid::unit(0.09, "lines"),
    linewidth = 0, fill = paper, colour = "#384840", fontface = "bold") +
  labs(title = "Four-reference sequence dot plot",
    subtitle = "Matching 9-letter starts on both forward axes · Numbers count dots · Lines show reported alignments")
