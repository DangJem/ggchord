# Dedicated coordinate contract for one circular sequence.

CoordCircular <- ggproto(
  "CoordCircular", CoordGgchord,
  resolve_annotation_registry = function(self, layer_geometry, layout) {
    ggchord_resolve_circular_annotation_registry(
      layer_geometry, layout, coord = self
    )
  }
)

#' Project a reference sequence onto a circle
#'
#' @inheritParams coord_chord
#' @param start_angle Initial angle in degrees counterclockwise from the top.
#'   The default `0` starts at twelve o'clock. The reference direction controls
#'   whether increasing sequence positions move clockwise or counterclockwise.
#' @param rings Multi-ring allocation mode: `"single"`, `"groups"`, or `"sequences"`.
#' @return A coordinate system for a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = type),
#'     data = subset(genes, seq_id == "A")
#'   ) +
#'   layout_sequences(gap = 12) +
#'   coord_circular()
coord_circular <- function(start_angle = 0, direction = "clockwise", xlim = NULL, ylim = NULL, expand = FALSE, clip = "on", fit = "geometry", ..., radius = NULL, rings = "single") {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("Unexpected coordinate argument")
  direction <- ggchord_coord_direction(start_angle, direction)
  settings <- ggchord_coord_settings(1, xlim, ylim, expand, clip, fit)
  rings <- ggchord_match_choice(rings, c("single", "groups", "sequences"), "rings")
  geometry_options <- list(radius = radius)
  ggproto(NULL, CoordCircular, !!!settings,
    rotation = (start_angle %% 360 + 90) %% 360, reference_direction = direction,
    ggchord_circular = TRUE, rings = rings, geometry_options = geometry_options)
}
