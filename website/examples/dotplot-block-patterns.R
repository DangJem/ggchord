library(ggchord)
library(ggplot2)
library(dplyr)

subject_order <- list(
  Baseline = c("A", "B", "C", "D"),
  Inversion = c("A", "-B", "C", "D"),
  `Insertion / deletion` = c("A", "B", "X", "C", "D"),
  Relocation = c("A", "C", "D", "B"),
  Duplication = c("A", "B", "B", "C", "D")
)

blocks <- function(accver, order) {
  data.frame(
    accver, feature_id = paste(accver, seq_along(order), sep = "-"),
    block = sub("^-", "", order),
    start = (seq_along(order) - 1L) * 20L + 1L, end = seq_along(order) * 20L,
    strand = ifelse(startsWith(order, "-"), "-", "+")
  )
}
query <- blocks("Q", c("A", "B", "C", "D"))
block_colours <- c(A = "#437FA6", B = "#AB4F2F", C = "#26867B", D = "#8164A0", X = "#D7DBD7")
paper <- "#FFFCF5"

make_views <- function(name, order) {
  subject <- blocks("S", order)
  features <- bind_rows(query, subject)
  references <- summarise(features, length = max(end), .by = accver)
  matches <- inner_join(
    transmute(query, block, qaccver = accver, qstart = start, qend = end, qstrand = strand),
    transmute(subject, block, saccver = accver, sstart = start, send = end, sstrand = strand),
    by = "block", relationship = "one-to-many"
  )

  ribbons <- ggchord(references) +
    geom_link_ribbon(aes(fill = block), data = matches, route = "straight",
      alpha = 0.53, colour = NA, gap = 0) +
    geom_seq(geometry = "line", linewidth = 0.3) +
    geom_feature(aes(fill = block), data = features, id = "blocks",
      shape = shape_feature("arrow_flush", head_length = 1.5),
      position = position_feature_offset(0), thickness = 3.5, colour = "white", linewidth = 0.25) +
    geom_feature_label(aes(label = block), anchor_layer = "blocks", size = 3.3, colour = "#152529",
      label_layout = layout_label_fixed(orientation = "horizontal",
        side = c(Q = "positive", S = "negative"), offset = 4), leader = "none") +
    scale_fill_manual(values = block_colours, guide = "none") +
    scale_seq_continuous(guide = "none") +
    layout_sequences(order = c("Q", "S")) +
    coord_collinear(fit = "labels") +
    labs(title = name) + theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.margin = margin(5, 4, 3, 4))

  if (name == "Baseline") {
    ribbons <- ribbons + geom_seq_label(aes(label = accver), anchor = "start", hjust = 1,
      size = 3.5, fontface = "bold",
      label_layout = layout_label_fixed(orientation = "horizontal", along = -1.8, offset = 0))
  }

  dots <- ggchord(references) +
    geom_dotplot_segment(aes(colour = block), data = matches, linewidth = 1.2, alpha = 1) +
    scale_colour_manual(values = block_colours, guide = "none") +
    layout_dotplot(x_order = "Q", y_order = "S") +
    coord_dotplot() +
    scale_x_continuous("Q", breaks = c(1, 40, 80)) +
    scale_y_continuous("S", breaks = c(1, 40, 80, 100)) +
    theme_minimal(base_size = 11) +
    theme(plot.background = element_rect(fill = paper, colour = NA),
      panel.background = element_rect(fill = paper, colour = NA),
      panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#DEE5E4"),
      plot.margin = margin(3, 9, 3, 4))
  list(ribbons = ribbons, dots = dots)
}
views <- Map(make_views, names(subject_order), subject_order)
rows <- c(lapply(views, "[[", "ribbons"), lapply(views, "[[", "dots"))
ggchord_fusion(unname(rows), layout_fusion_grid(ncol = 5, heights = c(0.65, 1))) +
  theme(plot.background = element_rect(fill = paper, colour = NA))
