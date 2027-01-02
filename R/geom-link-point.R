#' Draw paired reference positions as 0D points
#'
#' Plot observed position pairs (`seq_id`, `pos`, `seq_id2`, `pos2`) as points
#' with full ggplot2 point aesthetics (`shape`, `size`, `stroke`, `fill`,
#' `colour`, `alpha`). Requires a two-dimensional paired coordinate system such
#' as [coord_matrix()]; on 1D reference-path coordinates use [geom_link_line()].
#'
#' @param mapping Aesthetic mapping from `aes()` specifying `seq_id`, `pos`,
#'   `seq_id2`, `pos2` and optional visual channels.
#' @param data A point-pair table (including [as_ggchord_link()] with
#'   `kind = "point"`) or a function supplying one.
#' @param stat Use `"identity"` to preserve each observed pair.
#' @param position Use `"identity"` to preserve projected coordinates.
#' @param ... Additional fixed point aesthetics (`shape`, `size`, `stroke`,
#'   `fill`, `colour`, `alpha`).
#' @param location_type,location_type2 Cell anchor conventions (`"center"`,
#'   `"start"`, or `"end"`) for the two endpoints.
#' @param na.rm Suppress warnings for missing observations.
#' @param show.legend Logical or named logical for legend key contribution.
#' @param inherit.aes Whether to inherit plot mappings.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID.
#' @return A ggplot2 layer for addition to a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(seq_id = c("A", "B"), length = c(4, 4))
#' a <- data.frame(seq_id = "A", pos = 1:4, letter = c("A", "C", "A", "G"))
#' b <- data.frame(seq_id2 = "B", pos2 = 1:4, letter = c("T", "C", "A", "G"))
#' matches <- merge(a, b, by = "letter")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_point(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = letter),
#'     data = matches, size = 3
#'   ) +
#'   layout_matrix(x_order = "A", y_order = "B") +
#'   coord_matrix(expand = TRUE)
geom_link_point <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  caller <- "geom_link_point()"
  if (!ggchord_identity_stat(stat)) ggchord_stop(caller, ": use an identity Stat")
  if (!ggchord_is_data_identity(position)) ggchord_stop(caller, ": use an identity Position")
  dots <- ggchord_colour_dots(list(...), caller)
  ggchord_check_geom_params(dots, ggplot2::GeomPoint, caller)
  layer <- ggplot2::layer(
    data = data.frame(), mapping = aes(x = x, y = y),
    geom = ggplot2::GeomPoint, stat = "identity", position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes, check.aes = FALSE,
    params = c(list(na.rm = na.rm), dots)
  )
  layer$ggchord_type <- "link_point"
  layer$ggchord_params <- list(
    id = id,
    type = "link_point",
    location_type = ggchord_location_type(location_type, interval = FALSE),
    location_type2 = ggchord_location_type(location_type2 %||% location_type, interval = FALSE)
  )
  ggchord_capture_layer_input(layer, data, mapping, c("seq_id", "pos", "seq_id2", "pos2"))
}
