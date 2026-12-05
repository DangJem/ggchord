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
frames <- tidyr::expand_grid(query = seq_along(first), subject = seq_along(first)) |>
  mutate(xmin = first[query], xmax = last[query], ymin = first[subject], ymax = last[subject])

# @section overview
paper <- "#FFFCF5"
overview <- ggchord(sequences) +
  geom_rect(data = frames, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = paper, colour = "#C6BFAE", linewidth = 0.25, inherit.aes = FALSE) +
# @section drawing
  geom_dotplot_point(aes(fill = density), data = matches,
    shape = 21, stroke = 0, size = 0.66, alpha = 0.88) +
  geom_dotplot_segment(aes(colour = pident), data = observed$links, linewidth = 0.46) +
# @section detail
  scale_fill_manual("Dots per 1 kb × 1 kb cell", values = c(
    "1" = "#A1BFB4", "2–4" = "#6997A0", "5–9" = "#3C7982", "10+" = "#104A60"),
    guide = guide_legend(nrow = 1, order = 1,
      override.aes = list(shape = 21, size = 3.2, stroke = 0, alpha = 1))) +
  scale_colour_gradient("HSP identity (%)", low = "#D4874C", high = "#642642",
    limits = c(70, 100), breaks = c(70, 80, 90, 100),
    guide = guide_colourbar(direction = "horizontal", title.position = "top", order = 2,
      theme = theme(legend.key.width = grid::unit(36, "mm"),
        legend.key.height = grid::unit(2.6, "mm")))) +
  layout_dotplot(x_order = sequences$accver, y_order = sequences$accver,
    x_gap = observed$axis_gap, y_gap = observed$axis_gap) +
  coord_dotplot() +
  theme_ggchord_publication(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "bottom", legend.box = "horizontal",
    legend.title = element_text(size = 11, face = "bold"), legend.text = element_text(size = 10),
    legend.title.position = "top", legend.box.spacing = grid::unit(2, "mm"),
    plot.background = element_rect(fill = paper, colour = NA),
    panel.background = element_rect(fill = paper, colour = NA),
    legend.background = element_rect(fill = paper, colour = NA),
    legend.key = element_rect(fill = paper, colour = NA),
    plot.title.position = "panel", plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 11.5, colour = "#58615B", margin = margin(b = 8)),
    axis.text.x.top = element_text(size = 11, face = "bold", margin = margin(b = 5)),
    axis.text.y.left = element_text(size = 11, face = "bold", margin = margin(r = 5)))

# @section labels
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
