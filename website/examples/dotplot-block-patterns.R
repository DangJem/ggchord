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

blocks <- function(seq_id, order) {
  data.frame(
    seq_id, feature_id = paste(seq_id, seq_along(order), sep = "-"),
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
  references <- summarise(features, length = max(end), .by = seq_id)
  matches <- inner_join(
    transmute(query, block, seq_id = seq_id, start = start, end = end, strand = strand),
    transmute(subject, block, seq_id2 = seq_id, start2 = start, end2 = end, strand2 = strand),
    by = "block", relationship = "one-to-many"
  )

  ribbons <- ggchord(references, aes(seq_id = seq_id, length = length)) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          strand = strand, strand2 = strand2, fill = block),
      data = matches, route = "straight",
      alpha = 0.53, colour = NA, gap = 0) +
    geom_seq(shape = "line", linewidth = 0.3) +
    geom_feature(
      aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = block),
      data = features, id = "blocks",
      shape = shape_spec("arrow_flush", head_length = 1.5),
      position = position_offset(0), thickness = 3.5, colour = "white", linewidth = 0.25) +
    geom_feature_label(aes(label = block), layer = "blocks", size = 3.3, colour = "#152529",
      label_layout = label_layout_fixed(orientation = "horizontal",
        side = c(Q = "positive", S = "negative"), offset = 4), leader = "none") +
    scale_fill_manual(values = block_colours, guide = "none") +
    scale_seq_continuous(guide = "none") +
    layout_sequences(order = c("Q", "S")) +
    coord_collinear(fit = "labels") +
    labs(title = name) + theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      plot.margin = margin(5, 4, 3, 4))

  if (name == "Baseline") {
    ribbons <- ribbons + geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1,
      size = 3.5, fontface = "bold",
      label_layout = label_layout_fixed(orientation = "horizontal", offset_along = -1.8, offset = 0))
  }

  dots <- ggchord(references, aes(seq_id = seq_id, length = length)) +
    geom_dotplot_segment(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          strand = strand, strand2 = strand2, colour = block),
      data = matches, linewidth = 1.2, alpha = 1) +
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
