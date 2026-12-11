#' Draw an alignment consensus in each grid block
#'
#' Each visible row has one vote. Letters compare without regard to case,
#' including ambiguity codes. A tie displays `+` and an all-gap column
#' displays `-`. The summary cells have no source positions.
#' @inheritParams geom_grid
#' @param data An alignment, a rectangular cell table, or a data function.
#'   The default uses the displayed rows and columns of the plot alignment.
#' @return A character layer for [coord_grid()].
#' @export
#' @examples
#' alignment <- as_ggchord_alignment(c(A = "AC-G", B = "AT-G"), "DNA")
#' ggchord(alignment) +
#'   geom_grid() +
#'   geom_consensus() +
#'   coord_grid()
geom_consensus <- function(mapping = NULL, data = NULL, ...,
    na.rm = FALSE, show.legend = FALSE, inherit.aes = FALSE, id = auto_id()) {
  layer <- geom_grid(mapping, data, ..., na.rm = na.rm, show.legend = show.legend,
    inherit.aes = inherit.aes, id = id)
  layer$grid_consensus <- TRUE
  layer$geom <- ggproto(NULL, GeomGridConsensus)
  layer
}

ggchord_grid_link_arcs <- function(layer, plot, frame, metric) {
  caller <- "geom_link_line()"
  copy <- reconstruct_layer(layer, layer$data, layer$mapping)
  copy$ggchord_params$reference <- NULL
  pairs <- ggchord_resolve_layer_input(copy, plot$data)
  ggchord_require_columns(pairs, copy$ggchord_role_aes, caller)
  ggchord_project_integer(pairs$qpos, "qpos", caller)
  ggchord_project_integer(pairs$spos, "spos", caller)
  cells <- plot$ggchord_alignment
  ids <- as.character(pairs$qaccver)
  if (any(!ids %in% cells$accver) || any(!as.character(pairs$saccver) %in% cells$accver))
    ggchord_stop(caller, ": unknown grid row ID")
  if (any(ids != pairs$saccver)) ggchord_stop(caller, ": grid arc endpoints must share a row")
  if (any(pairs$qpos == pairs$spos)) ggchord_stop(caller, ": grid arc endpoints must be distinct")

  field <- if (copy$ggchord_params$grid_arc_space == "source") "pos" else "col"
  progress <- seq(0, 1, length.out = 41L)
  result <- lapply(seq_len(nrow(pairs)), function(i) {
    row <- cells[cells$accver == ids[i], , drop = FALSE]
    at <- match(c(pairs$qpos[i], pairs$spos[i]), row[[field]])
    if (anyNA(at)) ggchord_stop(caller, ": endpoint is missing from its grid row")
    available <- frame$blocks[frame$blocks$accver == ids[i], , drop = FALSE]
    ends <- available[match(row$col[at], available$col), , drop = FALSE]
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
