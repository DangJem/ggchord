#' Set annotation layout defaults for a view
#'
#' The generic scenario uses the geometry's defaults. The plasmid scenario
#' needs a circular reference and places otherwise unspecified interval
#' features and genes inside it. Label defaults depend on the anchor's role
#' and body region. Explicit positions and label layouts take precedence.
#'
#' @param preset Either `"generic"` or `"plasmid"`.
#' @param center_radius Optional minimum reserved centre radius in mm.
#' @param center_padding Padding in mm surrounding required centre content.
#' @param band_gap Minimum gap in mm between independent annotation bands.
#' @param on_failure Use `"error"` for unplaced optional labels, or `"warn"`
#'   to show an incomplete preview with their positions recorded.
#' @param outside_layout Circular arrangement for automatically placed exterior labels.
#'   `"contour"` orders horizontal labels along the circular outline, expanding
#'   crowded runs into fans. Text clearance from the outline depends on label
#'   height. Automatic callouts start with a short outward stem, then turn
#'   towards the near edge of the label. Set `leader = "straight"`
#'   on a label layer for a direct connection. `"perimeter"` uses the side
#'   queues and upper or lower fans. The default selects the contour for the plasmid scenario
#'   and the perimeter for generic views. Explicit layer arrangements win.
#' @return An annotation policy for addition to a ggchord view.
#' @examples
#' seqs <- data.frame(seq_id = "A", length = 1000, topology = "circular")
#' genes <- data.frame(seq_id = "A", start = c(160, 205), end = c(175, 220),
#'   strand = "+", label = c("First", "Second"))
#' p <- ggchord(seqs, aes(seq_id = seq_id, length = length, topology = topology)) +
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes, id = "genes"
#'   ) +
#'   geom_feature_label(aes(label = label), layer = "genes",
#'     label_layout = label_layout_repel(region = "outside")) +
#'   coord_circular(fit = "labels")
#' p + layout_annotations(preset = "circular_inside")
#' p + layout_annotations(preset = "circular_inside", outside_layout = "perimeter")
#' @export
layout_annotations <- function(preset = "default", center_radius = NULL, center_padding = 2, band_gap = 1, on_failure = "error", outside_layout = NULL) {
  ggchord_check_argument_names(sys.call(), sys.function())
  preset <- ggchord_match_choice(preset, c("default", "circular_inside"), "preset")
  scenario <- if (preset == "circular_inside") "plasmid" else "generic"
  outside <- outside_layout
  on_failure <- ggchord_match_arg(on_failure, c("error", "warn"))
  if (is.null(outside)) outside <- if (scenario == "plasmid") "contour" else "perimeter"
  outside <- ggchord_match_arg(outside, c("contour", "perimeter"))
  mm <- function(value, field) {
    if (length(value) != 1L || is.list(value))
      ggchord_stop(field, " must be a single physical distance")
    ggchord_physical_mm(value, field, nonnegative = TRUE)
  }
  structure(list(scenario = scenario, outside = outside,
    center_radius = if (!is.null(center_radius)) mm(center_radius, "center_radius"),
    center_padding = mm(center_padding, "center_padding"),
    band_gap = mm(band_gap, "band_gap"), on_failure = on_failure),
    class = "ggchord_annotation_policy")
}

#' @export
ggplot_add.ggchord_annotation_policy <- function(object, plot, ...) {
  if (!inherits(plot, "ggchord") || inherits(plot, "ggchord_fusion"))
    ggchord_stop("layout_annotations(): add the policy to an individual ggchord view")
  if (!is.null(plot$ggchord$annotation_policy))
    message("Replacing the annotation layout policy.")
  plot$ggchord$annotation_policy <- object
  plot$ggchord$ref <- new.env(parent = emptyenv())
  plot$ggchord$layout <- NULL
  plot
}

ggchord_annotation_policy <- function(plot) {
  plot$ggchord$annotation_policy %||% layout_annotations()
}

ggchord_validate_annotation_policy <- function(plot) {
  if (ggchord_annotation_policy(plot)$scenario == "plasmid" &&
      !isTRUE(plot$coordinates$ggchord_circular))
    ggchord_stop("layout_annotations(scenario = 'plasmid') requires coord_circular()")
  invisible(NULL)
}

ggchord_body_strategy <- function(declaration, role, policy) {
  if (!is_waiver(declaration)) return(list(position = declaration, origin = "explicit"))
  if (role %in% c("feature", "gene") && policy$scenario == "plasmid")
    return(list(position = position_lanes(side = "inside"), origin = "scenario"))
  if (identical(role, "gene"))
    return(list(position = position_lanes_strand(), origin = "geom"))
  list(position = position_identity(), origin = "identity")
}
