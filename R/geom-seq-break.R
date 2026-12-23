# Decorative endpoint marks for cropped linear sequence views.

#' Mark display breaks on reference paths
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional reference table or function selecting from the registered reference.
#' @param shape Symbol used at a display discontinuity.
#' @param size Positive physical size in millimetres, or an absolute grid unit.
#'   Use one size, a vector in display order, or sizes named by reference or
#'   display instance. An instance overrides its source. Unspecified copies
#'   use 2 mm. Both ends of a given copy use the same size.
#' @param position The identity Position or [position_offset()] to
#'   move the mark along the local normal.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details The source is the complete reference table with `seq_id` and `length`. A backbone can select an authoritative subset. An explicit complete table in geom_seq() can register a reference when the plot has no global data.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' display_windows <- data.frame(
#'   instance_id = c("A_left", "A_right"), seq_id = "A",
#'   start = c(1, 600), end = c(300, 1000), row_id = "A"
#' )
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   layout_sequences(windows = display_windows) +
#'   geom_seq() +
#'   geom_seq_break(shape = "double_slash", size = c(A = 2, A_right = 4)) +
#'   coord_collinear(segment_gap = 3)
geom_seq_break <- function(mapping = NULL, data = NULL, position = "identity", ..., shape = "slash", size = 2, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  mark <- ggchord_match_arg(ggchord_parse_feature_shape(shape)$name, c("slash", "double_slash", "zigzag"))
  size <- ggchord_physical_mm(size, "geom_seq_break(size)", nonnegative = TRUE)
  flat_size <- unlist(size, use.names = FALSE)
  if (!length(flat_size) || any(flat_size <= 0))
    ggchord_stop("geom_seq_break(): size must contain positive physical sizes")
  position <- ggchord_as_feature_position(position, "geom_seq_break()",
    allowed = "feature_offset")
  dots <- ggchord_colour_dots(list(...), "geom_seq_break()")
  ggchord_check_geom_params(dots, ggplot2::GeomPath, "geom_seq_break()")
  layer <- ggplot2::layer(
    data = ggchord_empty_seq_break_geometry(),
    mapping = aes(x = x, y = y, group = group),
    geom = ggplot2::GeomPath, stat = "identity", position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = c(list(na.rm = na.rm), dots)
  )
  layer$ggchord_type <- "seq_break"
  layer$ggchord_params <- list(id = id, type = "seq_break", mark = mark,
    size_mm = size, feature_position = position, physical_layout = TRUE)
  ggchord_capture_layer_input(layer, data, mapping, character())
}

ggchord_empty_seq_break_geometry <- function() data.frame(
  x = numeric(), y = numeric(), group = integer(), source_row = integer(),
  seq_id = character(), source_end = character(), display_end = character(),
  .component = character(), stringsAsFactors = FALSE)

# Automatic structural discontinuities are part of the sequence path style,
# independent of an optional user geom_seq_break() decoration layer.
ggchord_segment_break_geometry <- function(layout) {
  data <- layout$sequence_layout
  if (!"row_id" %in% names(data)) return(NULL)
  result <- list()
  for (i in seq_len(nrow(data))) for (side in c("left", "right")) {
    if (!isTRUE(data[[paste0("break_", side)]][i])) next
    x <- data[[if (side == "left") "xmin" else "xmax"]][i]
    width <- min(.02, data$gap_bp[i] * data$units_per_bp[i] * .4)
    for (stroke in c(-1, 1)) {
      result[[length(result) + 1L]] <- data.frame(
        x = x + stroke * width / 4 + c(-1, 1) * width / 4,
        y = data$y[i] + c(-1, 1) * .02,
        seq_id = data$seq_id[i],
        group = paste(data$seq_id[i], "segment-break", side, stroke, sep = "\r"),
        .component = "break", .decoration = "segment_break", stringsAsFactors = FALSE)
    }
  }
  if (length(result)) do.call(rbind, result) else NULL
}

ggchord_seq_break_flags <- function(data) {
  n <- nrow(data)
  number <- function(name) {
    value <- data[[name]]
    if (is.null(value) || !is.numeric(value)) rep(NA_real_, n) else value
  }
  first <- number(".source_start")
  origin <- number(".source_origin")
  first[!is.finite(first)] <- origin[!is.finite(first)]
  focused_start <- number(".focus_start")
  first[!is.finite(first)] <- focused_start[!is.finite(first)]
  last <- number(".source_end")
  focused_end <- number(".focus_end")
  last[!is.finite(last)] <- focused_end[!is.finite(last)]
  full_length <- number(".source_length")
  left <- is.finite(first) & first > 1
  right <- is.finite(last) & is.finite(full_length) & last < full_length
  for (side in c("left", "right")) {
    value <- data[[paste0(".truncated_", side)]]
    if (is.null(value)) next
    if (!is.logical(value)) ggchord_stop(
      "geom_seq_break(): .truncated_left/right must contain logical values")
    known <- !is.na(value)
    if (side == "left") left[known] <- value[known] else right[known] <- value[known]
  }
  list(left = left, right = right)
}

ggchord_seq_break_geometry <- function(data, params, layout, chord) {
  if (is.null(data) || !nrow(data)) return(ggchord_empty_seq_break_geometry())
  ggchord_require_columns(data, "seq_id", "geom_seq_break()")
  ids <- as.character(data$seq_id)
  ref <- layout$sequence_reference
  flags <- ggchord_seq_break_flags(data)
  sizes <- ggchord_geometry_parameter(params$size_mm, layout$seqs, chord, "geom_seq_break(size)", 2)
  # Geometry is built in the local path frame. Its tangent and normal can
  # have very different native lengths per mm on the final device.
  layout$track_projection_axis <- if (identical(ref$normal_axis, "x")) "vertical" else "horizontal"
  offsets <- ggchord_position_values(params$feature_position, "offset", data, layout)
  result <- list()
  add <- function(id, row, side, position) {
    basis <- ggchord_track_frame(position, id, layout)
    normal <- drop(basis$normal); tangent <- c(normal[2L], -normal[1L])
    directions <- ggchord_track_metric_vector(rbind(tangent, normal), id, layout)
    units <- ggchord_track_units(directions, layout)
    center <- drop(basis$base) + normal * offsets[row] * units[2L]
    size <- sizes[[id]] * units
    pattern <- switch(params$mark,
      slash = list(rbind(c(-.25, -.5), c(.25, .5))),
      double_slash = list(rbind(c(-.50, -.5), c(0, .5)),
        rbind(c(0, -.5), c(.50, .5))),
      zigzag = list(rbind(c(-.5, -.5), c(-.1, .5), c(.1, -.5), c(.5, .5))))
    for (points in pattern) {
      xy <- outer(points[, 1L] * size[1L], tangent) +
        outer(points[, 2L] * size[2L], normal)
      result[[length(result) + 1L]] <<- data.frame(
        x = center[1L] + xy[, 1L], y = center[2L] + xy[, 2L],
        group = length(result) + 1L, source_row = row, seq_id = id,
        source_end = side, display_end = if (ref$orientation[[id]] == -1)
          switch(side, left = "right", right = "left") else side, .component = "display_break")
    }
  }
  for (i in seq_along(ids)) {
    id <- ids[i]; len <- ref$lens[[id]]
    if (is.null(len)) next
    if (isTRUE(flags$left[i])) add(id, i, "left", 0)
    if (isTRUE(flags$right[i])) add(id, i, "right", len)
  }
  ggchord_rbind_fill(result) %||% ggchord_empty_seq_break_geometry()
}
