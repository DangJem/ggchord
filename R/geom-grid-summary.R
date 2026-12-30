#' Draw an alignment consensus in each grid block
#'
#' Each row of the declared analysis table has one vote. Letters compare without regard to case,
#' including ambiguity codes. A tie displays `+` and an all-gap column
#' displays `-`. The summary cells have no source positions.
#' With `aligned = FALSE`, an exploratory column summary also accepts
#' unequal-length rows and counts only observed cells in each column.
#' @inheritParams geom_grid
#' @param data An alignment cell table, or a function returning one.
#'   The default uses the entire registered alignment, unaffected by displayed rows or wrapping.
#' @return A character layer for [coord_grid()].
#' @export
#' @examples
#' alignment <- as_ggchord_alignment(c(A = "AC-G", B = "AT-G"), "DNA")
#' ggchord(alignment) +
#'   geom_grid() +
#'   geom_consensus() +
#'   coord_grid()
geom_consensus <- function(mapping = NULL, data = NULL, ...,
    gap_chars = c("-", "."), aligned = TRUE,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = FALSE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  gap_chars <- ggchord_validate_gap_chars(gap_chars, "geom_consensus()")
  if (!is.logical(aligned) || length(aligned) != 1L || is.na(aligned))
    ggchord_stop("geom_consensus(): aligned must be TRUE or FALSE")
  mapping <- ggchord_local_mapping(mapping, character(), "geom_consensus()")
  layer <- geom_grid(mapping, data, ..., gap_chars = gap_chars, aligned = aligned,
    na.rm = na.rm, show.legend = show.legend, inherit.aes = inherit.aes, id = id)
  layer$grid_consensus <- TRUE
  layer$geom <- ggproto(NULL, GeomGridConsensus, draw_key = layer$geom$draw_key)
  layer
}

ggchord_grid_link_arcs <- function(layer, plot, frame, metric) {
  caller <- "geom_link_line()"
  copy <- reconstruct_layer(layer, layer$data, layer$mapping)
  copy$ggchord_params$reference <- NULL
  pairs <- ggchord_resolve_layer_input(copy, plot$data)
  ggchord_require_columns(pairs, c("seq_id", "seq_id2", "pos", "pos2"), caller)
  ggchord_project_integer(pairs$pos, "pos", caller)
  ggchord_project_integer(pairs$pos2, "pos2", caller)
  cells <- plot$ggchord_alignment
  ids <- ggchord_grid_target_rows(cells, pairs$seq_id, pairs[["row_id"]], caller)
  targets <- ggchord_grid_target_rows(cells, pairs$seq_id2, pairs[["row_id2"]], caller)
  if (any(ids != targets)) ggchord_stop(caller, ": grid arc endpoints must share a row")
  if (any(pairs$pos == pairs$pos2)) ggchord_stop(caller, ": grid arc endpoints must be distinct")

  field <- if (copy$ggchord_params$grid_arc_space == "source") "pos" else "column"
  progress <- seq(0, 1, length.out = 41L)
  n <- nrow(pairs)
  source_rows <- split(seq_len(nrow(cells)), cells$row_id)
  display_rows <- split(seq_len(nrow(frame$blocks)), frame$blocks$row_id)
  first <- second <- rep(NA_integer_, n)
  missing <- logical(n)
  # Resolve both endpoints for a complete row at once, including gaps and
  # columns omitted from the visible domain, before producing arc vertices.
  for (i in split(seq_len(n), ids)) {
    row <- source_rows[[ids[i[1L]]]]
    available <- display_rows[[ids[i[1L]]]] %||% integer()
    q <- match(pairs$pos[i], cells[[field]][row])
    s <- match(pairs$pos2[i], cells[[field]][row])
    missing[i] <- is.na(q) | is.na(s)
    first[i] <- available[match(cells$column[row[q]], frame$blocks$column[available])]
    second[i] <- available[match(cells$column[row[s]], frame$blocks$column[available])]
  }
  from <- frame$blocks[first, , drop = FALSE]
  to <- frame$blocks[second, , drop = FALSE]
  visible <- !is.na(from$x) & !is.na(to$x)
  wrapped <- visible & from$block != to$block
  bad <- which(missing | wrapped)
  if (length(bad)) {
    if (missing[bad[1L]]) ggchord_stop(caller, ": endpoint is missing from its grid row")
    ggchord_stop(caller, ": endpoints span different wrapped blocks")
  }
  keep <- which(visible)
  span <- to$x[keep] - from$x[keep]
  height <- 6 * metric[2L] * sqrt(abs(span) / max(1, diff(frame$x)))
  arc_sign <- if (identical(copy$ggchord_params$route$side, "negative")) -1 else 1
  x <- if (length(keep)) sweep(outer(progress, span), 2L, from$x[keep], "+") else numeric()
  y <- if (length(keep)) sweep(outer(sin(pi * progress), arc_sign * height), 2L, from$y[keep] + 0.5 * arc_sign, "+") else numeric()
  group <- rep(keep, each = length(progress))
  geometry <- data.frame(x = as.vector(x), y = as.vector(y), group = group, source_row = group)
  copy$ggchord_input_mapping$group <- NULL
  copy <- ggchord_bind_visual_mapping(copy, plot)
  ggchord_draw_layer(copy, ggchord_attach_input_columns(geometry, pairs), pairs)
}
