#' Draw an alignment consensus in each grid block
#'
#' Each row of the declared analysis table has one vote. Letters compare without regard to case,
#' including ambiguity codes. A tie displays `+` and an all-gap column
#' displays `-`. The summary cells have no source positions.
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
  result <- lapply(seq_len(nrow(pairs)), function(i) {
    row <- cells[cells$row_id == ids[i], , drop = FALSE]
    at <- match(c(pairs$pos[i], pairs$pos2[i]), row[[field]])
    if (anyNA(at)) ggchord_stop(caller, ": endpoint is missing from its grid row")
    available <- frame$blocks[frame$blocks$row_id == ids[i], , drop = FALSE]
    ends <- available[match(row$column[at], available$column), , drop = FALSE]
    if (anyNA(ends$x)) return(NULL)
    if (ends$block[1L] != ends$block[2L])
      ggchord_stop(caller, ": endpoints span different wrapped blocks")
    span <- diff(ends$x)
    height <- 6 * metric[2L] * sqrt(abs(span) / max(1, diff(frame$x)))
    data.frame(x = ends$x[1L] + span * progress,
      y = ends$y[1L] + .5 + height * sin(pi * progress), group = i, source_row = i)
  })
  geometry <- ggchord_rbind_fill(result) %||% data.frame(
    x = numeric(), y = numeric(), group = integer(), source_row = integer())
  copy$ggchord_input_mapping$group <- NULL
  copy <- ggchord_bind_visual_mapping(copy, plot)
  ggchord_draw_layer(copy, ggchord_attach_input_columns(geometry, pairs), pairs)
}
