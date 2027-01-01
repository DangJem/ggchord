#' Highlight reference intervals
#' @export
#' @param pair_member Select a member of a paired reference.
#' @param location_type Cell position for each endpoint.
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param shape Preset name or [shape_spec()] specification. A fixed shape takes priority over its mapping.
#' @param thickness Interval thickness in mm or absolute grid units. Named values select
#'   references or biological strands, e.g. `c("+" = 2, "-" = 5)`. A missing
#'   strand uses 2 mm.
#' @param stat A compatible ggplot2 Stat or its name. See [geom_feature()] for
#'   source grouping and reuse during rendering.
#' @param position A compatible Position for placement of the layer geometry.
#' @param alpha Opacity from zero to one.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Provide one-based closed intervals with `seq_id`, `start` and
#' `end`. A strand or disjoint segments can be supplied where appropriate.
#' This shortcut uses the interval shapes listed in [geom_feature()].
#' The default `"block"` is drawn with `alpha = 0.25`.
#' It covers the complete cells from `start` through `end`, including both
#' ends. Thus `start = 1L, end = 2L` covers interbase boundaries 0 through 2.
#' Set both endpoints to 1 to highlight all of the first base.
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
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_region(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes, fill = "#E5B66A", thickness = 4
#'   ) +
#'   geom_seq() +
#'   coord_collinear()
geom_seq_region <- function(mapping = NULL, data = NULL, stat = "identity",
    position = ggplot2::waiver(), ..., pair_member = NULL, location_type = NULL,
    shape = "block", thickness = 2, alpha = 0.25, na.rm = FALSE, show.legend = NA,
    inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_annotation_layer(mapping, data, "interval", shape, !missing(shape), thickness,
    stat, position, c(list(alpha = alpha), list(...)), na.rm, show.legend, inherit.aes, id,
    feature_role = "region")
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- ggchord_validate_pair_member_arg(pair_member)
  layer$ggchord_params$style_defaults["alpha"] <- missing(alpha)
  layer
}
