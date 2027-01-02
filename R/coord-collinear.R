# Linear multi-sequence coordinates own their physical layout strategy.
CoordCollinear <- ggproto("CoordCollinear", CoordGgchord)

#' Project references along parallel axes
#'
#' Use `curvature` to bend the reference paths.
#'
#' @inheritParams coord_matrix
#' @param axis Direction of the reference paths, either `"x"` or `"y"`.
#' @return A coordinate system for a ggchord plot.
#' @param align Alignment of reference paths.
#' @param anchor Source anchor coordinates.
#' @param curvature Signed reference bend.
#' @param ... Reserved, must be empty.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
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
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = links
#'   ) +
#'   layout_sequences(orientation = c(A = 1, B = -1), gap = 8) +
#'   coord_collinear(axis = "x")
coord_collinear <- function(axis = "x", ratio = NULL, xlim = NULL, ylim = NULL, expand = FALSE,
    clip = "on", fit = "geometry", ..., align = NULL, anchor = NULL, curvature = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("Unexpected coordinate argument")
  axis <- ggchord_match_choice(axis, c("x", "y"), "axis")
  settings <- ggchord_coord_settings(ratio, xlim, ylim, expand, clip, fit)
  geometry_options <- list(align = align, anchor = anchor, curvature = curvature)
  ggproto(NULL, CoordCollinear, !!!settings,
    ggchord_collinear = TRUE, rotation = 0,
    collinear_align = "left",
    collinear_seq_axis = if (axis == "x") "horizontal" else "vertical",
    geometry_options = geometry_options)
}

ggchord_validate_coord_contract <- function(plot) {
  coord <- plot$coordinates
  ggchord_shared_axis(plot)
  if (!isTRUE(coord$ggchord_coord) && !isTRUE(coord$ggchord_matrix))
    ggchord_stop("ggchord(): choose a sequence coordinate system")
  if (any(unlist(plot$facet$params$free)) &&
      (!isTRUE(coord$ggchord_matrix) || !is.null(coord$ratio)))
    ggchord_stop("Free facet axes require coord_matrix(ratio = NULL)")
  if (isTRUE(plot$scales$get_scales("seq_position")$ggchord_grid_scale))
    ggchord_stop("scale_seq_discrete() requires coord_grid()")
  seq_sc <- plot$scales$get_scales("seq_position")
  if (isTRUE(coord$ggchord_matrix) && !is.null(seq_sc)) {
    has_expand <- !is.null(seq_sc$ggchord_expand) && !is_waiver(seq_sc$ggchord_expand)
    has_labels <- !is.null(seq_sc$ggchord_axis_spec$labels) && !is_waiver(seq_sc$ggchord_axis_spec$labels)
    if (isTRUE(seq_sc$ggchord_axis_guide_explicit) || (!has_expand && !has_labels)) {
      ggchord_stop("scale_seq_continuous(): in coord_matrix(), supply expand or labels (use scale_x_continuous()/scale_y_continuous() for native matrix axes)")
    }
  }
  value_scale <- plot$scales$get_scales("y")
  has_track <- any(vapply(plot$layers, function(layer)
    identical(layer$ggchord_type, "track") && !identical(layer$ggchord_params$track_kind, "tile"), logical(1)))
  if (has_track && !is.null(value_scale) && !identical(value_scale$get_transformation()$name, "identity"))
    ggchord_stop("Track heights use scale_y_continuous(transform = ...)")
  invisible(plot)
}
