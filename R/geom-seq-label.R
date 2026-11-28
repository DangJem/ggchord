#' Label reference sequences
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional reference table or function selecting from the registered reference.
#' @param anchor Position on the entity or reference path that anchors the text.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Labels read the registered reference. Use
#'   `layout_label_fixed(orientation = "tangent")` to align each label with
#'   its own backbone while keeping the text upright after a rotation or
#'   direction reversal. Set `angle` for a fixed text angle.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   accver = c("A", "B"), length = c(1000, 800),
#'   sequence_unit = "bp", topology = "linear"
#' )
#'
#' ggchord(seqs) +
#'   geom_seq() +
#'   geom_seq_label(
#'     aes(label = accver), anchor = "start",
#'     label_layout = layout_label_fixed(orientation = "horizontal", offset = 6, along = 4)
#'   ) +
#'   coord_collinear(fit = "labels")
#'
#' ggchord(seqs) + geom_seq_arrow() +
#'   geom_seq_label(label_layout = layout_label_fixed(orientation = "tangent", offset = 4)) +
#'   coord_chord(start_angle = 40)
geom_seq_label <- function(mapping = NULL, data = NULL, anchor = "middle",
    position = "identity", label_layout = layout_label_fixed(orientation = "horizontal", offset = 3),
    leader = "auto", ..., na.rm = FALSE, show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  anchor <- ggchord_match_arg(anchor, c("start", "middle", "end", "center"))
  if (missing(label_layout)) label_layout <- ggplot2::waiver()
  ggchord_domain_label(mapping, data, "identity", NULL, anchor, position,
    label_layout, leader, "sequence", list(...), na.rm, show.legend, inherit.aes, id)
}
