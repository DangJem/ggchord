#' Draw HSP alignments as Dotplot segments
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param stat Use the identity Stat to draw each original HSP.
#' @param position Use the identity Position to preserve the projected endpoints.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Each row represents one observed HSP on `qaccver` and `saccver`.
#' Supply ordered, one-based integer endpoints within each reference and
#' specify the slope with `qstrand` and `sstrand` or a relative direction.
#' [layout_dotplot()] controls the display direction of each axis.
#' Use [geom_dotplot_point()] for an observed pair of positions.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   accver = c("A", "B"), length = c(1000, 800),
#'   sequence_unit = "bp", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   qaccver = "A", saccver = "B", qstart = c(100, 400),
#'   qend = c(240, 620), sstart = c(150, 450), send = c(290, 650),
#'   qstrand = "+", sstrand = c("+", "-"),
#'   pident = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs) +
#'   geom_dotplot_segment(aes(colour = pident), data = links) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(ratio = 1) +
#'   scale_colour_gradient(limits = c(0, 100))
geom_dotplot_segment <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ...,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_dotplot_layer("segment", mapping, data, stat, position, list(...),
    na.rm, show.legend, inherit.aes, id)
}

#' Draw pairs of observed sequence positions as dots
#'
#' Put the query position on the horizontal axis and the subject position
#' on the vertical axis. Each row identifies one pair using one-based
#' `qpos` and `spos` within `qaccver` and `saccver`. For example, the
#' positions can be starts of identical words in two sequences. The caller
#' supplies the matches and can map their score or category to an aesthetic.
#' [layout_dotplot()] controls axis order and orientation.
#' @inheritParams geom_dotplot_segment
#' @param data A point-pair table or a function supplying one.
#' @param stat,position Use identity to preserve the observed pair.
#' @return A ggplot2 point layer for [coord_dotplot()].
#' @export
#' @examples
#' # Match the same letters on two short rulers.
#' a <- data.frame(qaccver = "A", qpos = 1:4, letter = c("A", "C", "A", "G"))
#' b <- data.frame(saccver = "B", spos = 1:4, letter = c("T", "C", "A", "G"))
#' matches <- merge(a, b, by = "letter")
#' seqs <- data.frame(accver = c("A", "B"), length = 4)
#' ggchord(seqs) +
#'   geom_dotplot_point(ggplot2::aes(colour = letter), data = matches, size = 3) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(expand = TRUE)
geom_dotplot_point <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., na.rm = FALSE, show.legend = NA,
    inherit.aes = TRUE, id = auto_id()) {
  ggchord_local_console_errors()
  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_dotplot_layer("point", mapping, data, stat, position, list(...),
    na.rm, show.legend, inherit.aes, id)
}

ggchord_dotplot_layer <- function(mark, mapping, data, stat, position, dots,
    na.rm, show.legend, inherit.aes, id) {
  caller <- paste0("geom_dotplot_", mark, "()")
  if (!ggchord_identity_stat(stat)) ggchord_stop(caller, ": use an identity Stat")
  if (!ggchord_is_data_identity(position)) ggchord_stop(caller, ": use an identity Position")
  geom <- if (mark == "point") ggplot2::GeomPoint else GeomAlignmentSegment
  axes <- if (mark == "point") aes(x = x, y = y) else aes(x = x, y = y, xend = xend, yend = yend)
  roles <- if (mark == "point") c("qaccver", "qpos", "saccver", "spos") else
    c("qaccver", "qstart", "qend", "saccver", "sstart", "send", "qstrand", "sstrand", "direction")
  dots <- ggchord_colour_dots(dots, caller)
  ggchord_check_geom_params(dots, geom, caller)
  layer <- ggplot2::layer(
    data = data.frame(), mapping = axes, geom = geom, stat = "identity", position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes, check.aes = FALSE,
    params = c(list(na.rm = na.rm), dots)
  )
  layer$ggchord_type <- "alignment"
  layer$ggchord_params <- list(id = id, type = "alignment", dotplot_mark = mark)
  ggchord_capture_layer_input(layer, data, mapping, roles)
}

GeomAlignmentSegment <- ggproto("GeomAlignmentSegment", ggplot2::GeomSegment,
  default_aes = aes(colour = "#59636D", alpha = .6, linewidth = .4, linetype = 1))
