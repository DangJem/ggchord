#' Draw HSP alignments as Dotplot segments
#' @param location_type,location_type2 Cell anchor conventions for the two endpoints.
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
#' @details Each row represents one observed HSP on `seq_id` and `seq_id2`.
#' Supply ordered, one-based integer endpoints within each reference and
#' supply `strand` and `strand2` or relative evidence in the `direction`
#' data column. Prepare this evidence before plotting;
#' aesthetic mappings must not rewrite it.
#' [layout_dotplot()] controls the display direction of each axis.
#' Use [geom_dotplot_point()] for an observed pair of positions.
#' @examples
#' library(ggplot2)
#'
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_dotplot_segment(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2, colour = identity_pct),
#'     data = links
#'   ) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(ratio = 1) +
#'   scale_colour_gradient(limits = c(0, 100))
geom_dotplot_segment <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_dotplot_layer("segment", mapping, data, stat, position, list(...),
    na.rm, show.legend, inherit.aes, id)
  layer$ggchord_params$location_type <- ggchord_location_type(location_type, TRUE)
  layer$ggchord_params$location_type2 <- ggchord_location_type(location_type2 %||% location_type, TRUE)
  layer
}

#' Draw pairs of observed sequence positions as dots
#'
#' Put the query position on the horizontal axis and the subject position
#' on the vertical axis. Each row identifies one pair using one-based
#' `pos` and `pos2` within `seq_id` and `seq_id2`. For example, the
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
#' a <- data.frame(seq_id = "A", pos = 1:4, letter = c("A", "C", "A", "G"))
#' b <- data.frame(seq_id2 = "B", pos2 = 1:4, letter = c("T", "C", "A", "G"))
#' matches <- merge(a, b, by = "letter")
#' seqs <- data.frame(seq_id = c("A", "B"), length = 4)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_dotplot_point(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = letter),
#'     data = matches, size = 3
#'   ) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(expand = TRUE)
geom_dotplot_point <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_dotplot_layer("point", mapping, data, stat, position, list(...),
    na.rm, show.legend, inherit.aes, id)
  layer$ggchord_params$location_type <- ggchord_location_type(location_type)
  layer$ggchord_params$location_type2 <- ggchord_location_type(location_type2 %||% location_type)
  layer
}

#' Draw dual-interval rectangles on a Dotplot plane
#'
#' Projects pairs of one-based closed intervals `(start, end)` on `seq_id` and
#' `(start2, end2)` on `seq_id2` as rectangles on the two reference axes of
#' [coord_dotplot()]. Typical inputs are precomputed window similarity,
#' containment, or sequence identity matrices.
#' @inheritParams geom_dotplot_segment
#' @param data A dual-interval matrix table or a function supplying one.
#' @param stat,position Use identity to preserve exact interval boundaries.
#' @return A ggplot2 rectangle layer for [coord_dotplot()].
#' @export
#' @examples
#' library(ggplot2)
#' seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 100))
#' wins <- data.frame(
#'   seq_id = "A", start = c(1, 51, 1, 51), end = c(50, 100, 50, 100),
#'   seq_id2 = "B", start2 = c(1, 1, 51, 51), end2 = c(50, 50, 100, 100),
#'   identity = c(96, 20, 18, 94)
#' )
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_dotplot_rect(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity),
#'     data = wins
#'   ) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot(ratio = 1)
geom_dotplot_rect <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_dotplot_layer("rect", mapping, data, stat, position, list(...),
    na.rm, show.legend, inherit.aes, id)
  layer$ggchord_params$location_type <- ggchord_location_type(location_type, TRUE)
  layer$ggchord_params$location_type2 <- ggchord_location_type(location_type2 %||% location_type, TRUE)
  layer
}

ggchord_dotplot_layer <- function(mark, mapping, data, stat, position, dots,
    na.rm, show.legend, inherit.aes, id) {
  caller <- paste0("geom_dotplot_", mark, "()")
  if (!ggchord_identity_stat(stat)) ggchord_stop(caller, ": use an identity Stat")
  if (!ggchord_is_data_identity(position)) ggchord_stop(caller, ": use an identity Position")
  geom <- if (mark == "point") ggplot2::GeomPoint else
    if (mark == "rect") ggplot2::GeomRect else GeomAlignmentSegment
  axes <- if (mark == "point") aes(x = x, y = y) else
    if (mark == "rect") aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax) else
    aes(x = x, y = y, xend = xend, yend = yend)
  roles <- if (mark == "point") c("seq_id", "pos", "seq_id2", "pos2") else
    if (mark == "rect") c("seq_id", "start", "end", "seq_id2", "start2", "end2") else
    c("seq_id", "start", "end", "seq_id2", "start2", "end2", "strand", "strand2", "direction")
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
  default_aes = ggplot2::aes(colour = "#59636D", fill = NA, alpha = .6, linewidth = .4, linetype = 1),
  draw_panel = function(self, data, panel_params, coord, ...) {
    if ("fill" %in% names(data)) {
      use_fill <- is.na(data$colour) & !is.na(data$fill)
      if (any(use_fill)) data$colour[use_fill] <- data$fill[use_fill]
    }
    ggproto_parent(ggplot2::GeomSegment, self)$draw_panel(data, panel_params, coord, ...)
  })
