#' Draw interval-to-interval links
#' @param location_type,location_type2 Cell anchor conventions for the two endpoints.
#' @param crossing Policy for crossing intermediate rings on radial routes.
#' @param shape Link geometry preset or compatible shape specification.
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position `"identity"` or [position_offset_ends()] for independent
#'   offsets along each endpoint's local reference normal.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#'   The default outline is muted green (#53776A), 0.18 mm wide. Set
#'   `colour = NA` to omit it. When `linetype` is omitted and unmapped, visible outlines connecting
#'   nonadjacent rows or radial spokes are dashed. Radial adjacency is cyclic.
#'   Set `tip` to `"from"`, `"to"` or `"both"` for a directional tip, with
#'   `tip_length` in mm, capped at half the available centreline. With smooth
#'   avoidance between distinct straight collinear rows, the decorative tip
#'   starts inside the clear corridor; the recorded interval fronts stay intact.
#'   Endpoint colours use `fill_from` and `fill_to` with
#'   `fill_mode = "endpoint"`, supplied as fixed colours or using explicit scales.
#' @param route Choose curved or straight routes, or a shared corridor where supported.
#'   On a curved collinear route, an explicit positive `bulge` clears the high
#'   coordinate end of intervening rows by that fraction of the longest visible
#'   backbone. Radial curves with positive `bulge` clear intermediate spoke tips.
#' @param fill_mode Use solid fill or map independent query and subject endpoint colours.
#' @param gap Nonnegative clearance in mm between a ribbon front and the edge of
#'   the sequence or avoided feature. Accepts flexible per-sequence values.
#' @param avoid Use `"none"` for a constant sequence gap (the default), or `"smooth"`
#'   to follow the facing feature outlines at ribbon endpoints.
#' @param avoid_strength A number from 0 to 1 controlling how far the rounded
#'   transitions extend. With `avoid = "smooth"`, 0 follows contours most closely
#'   and 1 gives wider transitions. The minimum clearance applies at every strength.
#' @param coord_space In [coord_grid()], NULL uses `"source"` for original sequence
#'   positions. Use `"column"` for original grid column IDs. In both spaces
#'   `seq_id` and `seq_id2` identify source sequences. Use `row_id` and `row_id2`
#'   to select a displayed row when a source is repeated.
#'   Leave NULL for sequence paths and Fusion composition links.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @details On a Fusion root, provide a relationship data frame and use
#'   `panel_path` and `panel_path2`, `instance_id` and `instance_id2`, and
#'   `facet` and `facet2` as optional endpoint roles in the data or in `aes()`.
#'   Facets are named lists of facet values. Paths can be single IDs or list
#'   columns of character vectors. Omitted selectors must resolve uniquely.
#'   Fusion uses identity Stat and Position, straight or curved routes, and
#'   native visual scales. Endpoints are projected on the actual backbone
#'   without an additional gap or obstacle routing.
#' @param tip Optional decorative arrowhead placement on ribbon ends (`"none"`, `"from"`, `"to"`, or `"both"`).
#' @param tip_length Length of ribbon endpoint arrowheads in mm.
#' @return A ggplot2 layer for addition to a plot.
#' @details Source references are `seq_id` and `seq_id2`. Point links consume `pos` and `pos2`. Interval links and alignment segments consume closed interval endpoints on both references. Supply reliable `strand` and `strand2` or explicit relative evidence in the `direction`
#' data column when the geometry requires it. Prepare this evidence
#' before plotting; aesthetic mappings must not rewrite it.
#' Ribbons retain same-reference and non-neighbouring relationships. A
#' same-row linear ribbon needs a curved route. A shared route retains
#' independent source relationships and uses `corridor_width` in mm.
#' Smooth avoidance follows the facing feature outlines while preserving the
#' original interval endpoints and the route through intervening references.
#' Tip decoration is recorded separately from the source interval fronts.
#' @details In one Grid panel, connect two distinct displayed rows with
#'   identity Stat and Position and a straight or curved route. Both complete
#'   intervals must lie in the same wrapped block. A front spans the outer
#'   edges of the first and last cells, including interior alignment gaps.
#'   Reversing the display order is supported. Missing columns, clipped cells
#'   and reordered intervals that are no longer consecutive raise errors.
#'   Adjacent linked rows reserve room for the ribbon and its endpoint gaps.
#'   Grid routes use no shared corridor, explicit bulge, obstacle avoidance
#'   or decorative tips.
#'
#' In a [ggchord_fusion()] composition, a registered [coord_grid()] panel can
#' supply a ribbon endpoint. Add the ribbon to the composition. The complete
#' interval must be visible on one displayed row in one wrapped block.
#' The ribbon meets the facing cell edge. Alignment gaps inside the interval
#' remain part of its displayed width.
#' Use [geom_link_segment()] for 1D oriented alignment segments on [coord_matrix()],
#' or `geom_link_ribbon()` itself on [coord_matrix()] for 2D interval Cartesian rectangles.
#' @examples
#' seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
#'
#' link <- data.frame(
#'   seq_id = "A", start = 20, end = 45, seq_id2 = "B", start2 = 10, end2 = 35
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = link
#'   ) +
#'   coord_chord()
#'
#' oriented <- transform(link, strand = "+", strand2 = "-",
#'   from = "Query", to = "Subject")
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2,
#'         fill_from = from, fill_to = to),
#'     data = oriented, route = "straight", fill_mode = "endpoint", tip = "to"
#'   ) +
#'   ggplot2::scale_fill_manual(
#'     name = "Ribbon end", aesthetics = c("fill_from", "fill_to"),
#'     values = c(Query = "#187B77", Subject = "#A2583B")
#'   ) +
#'   coord_collinear()
#'
#' local_match <- data.frame(
#'   seq_id = "A", start = 20, end = 30,
#'   seq_id2 = "A", start2 = 60, end2 = 75
#' )
#'
#' ggchord(
#'   seqs[seqs$seq_id == "A", ],
#'   aes(seq_id = seq_id, length = length)
#' ) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = local_match, route = "curve"
#'   ) +
#'   coord_collinear()
#'
#' branches <- data.frame(
#'   seq_id = "A", start = 20, end = 35,
#'   seq_id2 = "B", start2 = c(8, 42), end2 = c(21, 55)
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = branches, route = "shared", corridor_width = 2
#'   ) +
#'   coord_chord()
#'
#' aligned <- as_ggchord_alignment(c(A = "AC-GTAACGT", B = "AGCTA-GC-T"), "DNA")
#' source_match <- data.frame(
#'   seq_id = "A", start = 2, end = 3, seq_id2 = "B", start2 = 2, end2 = 4
#' )
#' column_match <- data.frame(
#'   seq_id = "A", start = 6, end = 8, seq_id2 = "B", start2 = 7, end2 = 10
#' )
#'
#' ggchord(aligned) +
#'   geom_grid() +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = source_match, coord_space = "source", fill = "#187B77"
#'   ) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = column_match, coord_space = "column", route = "straight",
#'     fill = "#A2583B"
#'   ) +
#'   layout_grid(columns_per_line = 5, gap = 10) +
#'   scale_fill_residue("DNA") +
#'   coord_grid()
#'
#' overview <- ggchord(
#'   seqs[seqs$seq_id == "A", ],
#'   aes(seq_id = seq_id, length = length)
#' ) +
#'   geom_seq() +
#'   coord_collinear()
#' mapped <- as_ggchord_alignment(
#'   c(C = "AC-GT"), alphabet = "DNA",
#'   source_data = data.frame(row_id = "C", start = 8, strand = "+", source_length = 20)
#' )
#' detail <- ggchord(mapped) +
#'   geom_grid() +
#'   scale_fill_residue("DNA") +
#'   coord_grid()
#' match <- data.frame(
#'   seq_id = "A", start = 20, end = 45, panel_path = "overview",
#'   seq_id2 = "C", start2 = 8, end2 = 10, panel_path2 = "detail"
#' )
#'
#' areas <- data.frame(
#'   panel = c("overview", "detail"),
#'   xmin = c(.09, .20), xmax = c(.91, .52),
#'   ymin = c(.62, .20), ymax = c(.85, .45)
#' )
#'
#' ggchord_fusion(list(overview = overview, detail = detail)) +
#'   layout_fusion(areas) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         panel_path = panel_path, panel_path2 = panel_path2),
#'     data = match, route = "curve", fill = "#187B77", alpha = .45
#'   )
geom_link_ribbon <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL, route = "curve",
    crossing = "auto", shape = "ribbon", tip = "none", tip_length = NULL, fill_mode = "solid",
    gap = 0.4, avoid = "none", avoid_strength = 0.5, coord_space = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function(), dots = "fill")
  caller <- "geom_link_ribbon()"
  route_explicit <- !missing(route)
  crossing_explicit <- !missing(crossing)
  gap_explicit <- !missing(gap)
  avoid_explicit <- !missing(avoid)
  avoid_strength_explicit <- !missing(avoid_strength)
  tip_explicit <- !missing(tip)
  fill_mode_supplied <- !missing(fill_mode)
  tip_length_supplied <- !missing(tip_length)
  declared <- !missing(position)
  space <- coord_space
  crossing <- ggchord_match_choice(crossing, c("auto", "allow", "avoid", "error"), "crossing")
  if (route != "radial" && crossing != "auto") ggchord_stop("crossing requires route = 'radial'")
  if (!identical(ggchord_parse_feature_shape(shape)$name, "ribbon")) ggchord_stop("Ribbon shape must be ribbon")
  if (!is.null(space)) space <- ggchord_match_choice(space, c("source", "column"), "space")
  fill_mode <- ggchord_match_arg(fill_mode, c("solid", "endpoint"))
  fusion_controls <- c(if (gap_explicit) "gap", if (avoid_explicit) "avoid",
    if (avoid_strength_explicit) "avoid_strength",
    if (fill_mode_supplied && fill_mode != "solid") "fill_mode")
  position <- ggchord_as_feature_position(position, caller, allowed = "link_endpoints")
  raw_dots <- list(...)
  explicit_params <- c(
    if (route_explicit) "route",
    if (crossing_explicit) "crossing",
    if (gap_explicit) "gap",
    if (avoid_explicit) "avoid",
    if (avoid_strength_explicit) "avoid_strength",
    if (tip_explicit) "tip",
    if (tip_length_supplied) "tip_length",
    if (fill_mode_supplied) "fill_mode",
    if (declared) "position",
    intersect(names(raw_dots), c("curvature", "bulge", "side", "arc_scale", "corridor_width"))
  )
  dots <- ggchord_colour_dots(raw_dots, caller)
  if (".front_axis" %in% names(dots)) ggchord_stop(caller, ": .front_axis is internal")
  gap <- ggchord_physical_mm(gap, "geom_link_ribbon(): gap", TRUE)
  avoid <- ggchord_match_arg(avoid, c("none", "smooth"))
  if (!is.numeric(avoid_strength) || length(avoid_strength) != 1L ||
      !is.finite(avoid_strength) || avoid_strength < 0 || avoid_strength > 1)
    ggchord_stop(caller, ": avoid_strength must be a number from 0 to 1")
  controls <- ggchord_link_route(route, dots, caller)
  dots <- controls$dots
  controls$dots <- NULL
  controls$crossing <- crossing
  controls$location_type <- ggchord_location_type(location_type, interval = TRUE)
  controls$location_type2 <- ggchord_location_type(location_type2 %||% location_type, interval = TRUE)
  tip <- ggchord_match_arg(tip, c("none", "from", "to", "both"))
  if (tip == "none" && !is.null(tip_length))
    ggchord_stop(caller, ": tip_length requires a tip")
  tip_length <- ggchord_physical_mm(tip_length %||% 2, "tip_length", TRUE)
  if (length(tip_length) != 1L || tip_length <= 0)
    ggchord_stop(caller, ": tip_length must be positive")
  dots[c("tip", "tip_length")] <- NULL
  used <- c(names(mapping), names(dots))
  if ((fill_mode == "solid" && any(c("fill_from", "fill_to") %in% used)) ||
      (fill_mode == "endpoint" && "fill" %in% used))
    ggchord_stop(caller, ": select the fill channels for the requested fill_mode")
  special <- ggchord_ribbon_stat(stat, dots)
  dots <- special$geom_parameters
  geom <- GeomRibbonFlow
  ggchord_check_geom_params(dots, geom, caller,
    stat = if (is.null(special$stat)) stat else ggplot2::StatIdentity)
  parameters <- if (is.null(special$stat)) ggchord_split_source_stat(stat, dots, geom) else list(geom = dots)
  layer <- ggplot2::layer(
    data = data.frame(x = numeric(), y = numeric(), group = integer()),
    mapping = aes(x = x, y = y, group = group),
    stat = "identity", geom = geom, position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    check.aes = FALSE, params = c(list(na.rm = na.rm, flow = fill_mode == "endpoint",
      tip = tip, tip_length = tip_length), parameters$geom)
  )
  layer$ggchord_type <- "ribbon"
  layer$ggchord_params <- list(id = id, type = "ribbon", route = controls,
    ribbon_ctrl_point = controls, front_gap_mm = gap,
    avoid_strength = avoid_strength, link_avoid = avoid,
    feature_position = position, position_explicit = declared, tip = tip, fill_mode = fill_mode,
    physical_layout = TRUE,
    ribbon_color_scheme = "single", ribbon_alpha = .6,
    link_branch = if (controls$route == "shared") "query" else "none",
    link_branch_fraction = .15, source_stat = parameters$stat, grid_ribbon_space = space,
    explicit_params = explicit_params)
  layer <- ggchord_capture_layer_input(layer, data, mapping,
    c("seq_id", "start", "end", "seq_id2", "start2", "end2",
      "strand", "strand2", "direction", "row_id", "row_id2", ggchord_fusion_link_roles))
  layer$ggchord_params$fusion_controls <- union(fusion_controls,
    c(if (tip != "none") "tip", if (tip_length_supplied) "tip_length"))
  if (!is.null(special$stat)) layer <- ggchord_apply_ribbon_stat(layer, special)
  layer
}

# Rendering hooks used during layer assembly. Ribbons use the standard
# aesthetic dictionary in both endpoint and solid modes.
ggchord_inherit_ribbon_linetype <- function(layer, mapping) layer
