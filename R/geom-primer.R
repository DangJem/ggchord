#' Draw primer binding intervals
#' @export
#' @param pair_member Select a member of a paired reference.
#' @param location_type Cell position for each endpoint.
#' @param coord_space Address space for the interval.
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param shape Preset name or [shape_spec()] specification. A fixed shape takes priority over its mapping.
#' @param thickness Interval thickness in mm or absolute grid units. Named values select
#'   references or biological strands, e.g. `c("+" = 2, "-" = 5)`. A missing
#'   strand uses 2 mm.
#' @param stat A compatible ggplot2 Stat or its name. See [geom_feature()] for
#'   source grouping and reuse during rendering.
#' @param position A compatible Position for placement of the layer geometry.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Provide one-based closed intervals with `seq_id`, `start` and
#' `end`. A strand or disjoint segments can be supplied where appropriate.
#' This shortcut uses the interval shapes listed in [geom_feature()].
#' The default `"arrow"` follows the reference path with a narrow directional stroke.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' primers <- data.frame(
#'   seq_id = "A", feature_id = c("p1", "p2"),
#'   start = c(80, 700), end = c(100, 720),
#'   strand = c("+", "-"), label = c("Forward", "Reverse")
#' )
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_seq(shape = "double", thickness = 3) +
#'   geom_primer(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = primers, thickness = 0.6, id = "primers"
#'   ) +
#'   coord_circular()
geom_primer <- function(mapping = NULL, data = NULL, stat = "identity",
    position = ggplot2::waiver(), ..., pair_member = NULL, location_type = NULL,
    coord_space = "auto", shape = "arrow", thickness = 2, na.rm = FALSE, show.legend = NA,
    inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_annotation_layer(mapping, data, "interval", shape, !missing(shape), thickness,
    stat, position, list(...), na.rm, show.legend, inherit.aes, id,
    feature_role = "primer")
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- ggchord_validate_pair_member_arg(pair_member)
  layer$ggchord_params$space <- ggchord_match_choice(coord_space, c("auto", "source", "column"), "coord_space")
  layer
}
