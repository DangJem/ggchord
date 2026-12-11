#' Draw interval-to-interval links
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position `"identity"` or [position_link_endpoints()] for independent
#'   offsets along each endpoint's local reference normal.
#' @param route Choose curved or straight routes, or a shared corridor where supported.
#'   On a curved collinear route, an explicit positive `bulge` clears the high
#'   coordinate end of intervening rows by that fraction of the longest visible
#'   backbone. Radial curves with positive `bulge` clear intermediate spoke tips.
#' @param fill_mode Use solid fill or map independent query and subject endpoint colours.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#'   The default outline is muted green (#53776A), 0.18 mm wide. Set
#'   `colour = NA` to omit it. When `linetype` is omitted and unmapped, visible outlines connecting
#'   nonadjacent rows or radial spokes are dashed. Radial adjacency is cyclic.
#'   Set `tip` to `"from"`, `"to"` or `"both"` for a directional tip, with
#'   `tip_length` in mm. Endpoint colours use `fill_from` and `fill_to` with
#'   `fill_mode = "endpoint"`, supplied as fixed colours or using explicit scales.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @param gap Nonnegative clearance in mm between a ribbon front and the edge of
#'   the sequence or avoided feature. Accepts flexible per-sequence values.
#' @param avoid Use `"none"` for a constant sequence gap (the default), or `"smooth"`
#'   to follow the facing feature outlines at ribbon endpoints.
#' @param avoid_strength A number from 0 to 1 controlling how far the rounded
#'   transitions extend. With `avoid = "smooth"`, 0 follows contours most closely
#'   and 1 gives wider transitions. The minimum clearance applies at every strength.
#' @param space Required in [coord_grid()]. Use `"source"` for original
#'   sequence positions or `"column"` for original grid column IDs. In both
#'   cases `qaccver` and `saccver` are displayed row IDs. Leave this argument
#'   NULL for sequence paths and Fusion composition links.
#' @details On a Fusion root, provide a relationship data frame and use
#'   `qpanel_path` and `spanel_path`, `qinstance` and `sinstance`, and
#'   `qfacet` and `sfacet` as optional endpoint roles in the data or in `aes()`.
#'   Facets are named lists of facet values. Paths can be single IDs or list
#'   columns of character vectors. Omitted selectors must resolve uniquely.
#'   Fusion uses identity Stat and Position, straight or curved routes, and
#'   native visual scales. Endpoints are projected on the actual backbone
#'   without an additional gap or obstacle routing.
#' @return A ggplot2 layer for addition to a plot.
#' @details Source references are `qaccver` and `saccver`. Point links consume `qpos` and `spos`. Interval links and alignment segments consume closed interval endpoints on both references. Supply reliable `qstrand` and `sstrand` or explicit relative direction when the geometry requires it.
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
#' Use [geom_dotplot_segment()] for interval pairs on Dotplot axes.
#' @examples
#' seqs <- data.frame(accver = c("A", "B"), length = c(100, 80))
#'
#' link <- data.frame(
#'   qaccver = "A", qstart = 20, qend = 45, saccver = "B", sstart = 10, send = 35
#' )
#'
#' ggchord(seqs) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(data = link) +
#'   coord_chord()
#'
#' oriented <- transform(link, qstrand = "+", sstrand = "-",
#'   from = "Query", to = "Subject")
#'
#' ggchord(seqs) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(
#'     aes(fill_from = from, fill_to = to),
#'     data = oriented, route = "straight", fill_mode = "endpoint", tip = "to"
#'   ) +
#'   ggplot2::scale_fill_manual(
#'     name = "Ribbon end", aesthetics = c("fill_from", "fill_to"),
#'     values = c(Query = "#187B77", Subject = "#A2583B")
#'   ) +
#'   coord_collinear()
#'
#' local_match <- data.frame(
#'   qaccver = "A", qstart = 20, qend = 30,
#'   saccver = "A", sstart = 60, send = 75
#' )
#'
#' ggchord(seqs[seqs$accver == "A", ]) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(data = local_match, route = "curve") +
#'   coord_collinear()
#'
#' branches <- data.frame(
#'   qaccver = "A", qstart = 20, qend = 35,
#'   saccver = "B", sstart = c(8, 42), send = c(21, 55)
#' )
#'
#' ggchord(seqs) +
#'   geom_seq_arrow() +
#'   geom_link_ribbon(data = branches, route = "shared", corridor_width = 2) +
#'   coord_chord()
#'
#' aligned <- as_ggchord_alignment(c(A = "AC-GTAACGT", B = "AGCTA-GC-T"), "DNA")
#' source_match <- data.frame(
#'   qaccver = "A", qstart = 2, qend = 3, saccver = "B", sstart = 2, send = 4
#' )
#' column_match <- data.frame(
#'   qaccver = "A", qstart = 6, qend = 8, saccver = "B", sstart = 7, send = 10
#' )
#'
#' ggchord(aligned) +
#'   geom_grid() +
#'   geom_link_ribbon(data = source_match, space = "source", fill = "#187B77") +
#'   geom_link_ribbon(data = column_match, space = "column", route = "straight",
#'     fill = "#A2583B") +
#'   layout_grid(line_width = 5, row_gap = 10) +
#'   scale_fill_residue("DNA") +
#'   coord_grid()
#'
#' overview <- ggchord(seqs[seqs$accver == "A", ]) +
#'   geom_seq() +
#'   coord_collinear()
#' mapped <- as_ggchord_alignment(
#'   c(C = "AC-GT"), alphabet = "DNA",
#'   source_data = data.frame(accver = "C", start = 8, strand = "+", source_length = 20)
#' )
#' detail <- ggchord(mapped) +
#'   geom_grid() +
#'   scale_fill_residue("DNA") +
#'   coord_grid()
#' match <- data.frame(
#'   qaccver = "A", qstart = 20, qend = 45, qpanel_path = "overview",
#'   saccver = "C", sstart = 8, send = 10, spanel_path = "detail"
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
#'   geom_link_ribbon(data = match, route = "curve", fill = "#187B77", alpha = .45)
geom_link_ribbon <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", route = "curve", fill_mode = "solid", ...,
    na.rm = FALSE, show.legend = NA, inherit.aes = TRUE, id = auto_id(),
    gap = 0.4, avoid = "none", avoid_strength = 0.5, space = NULL) {
  ggchord_local_console_errors()
  call <- match.call(function(...) NULL, sys.call(), envir = parent.frame())
  if ("fill" %in% names(call) && !"fill_mode" %in% names(call)) {
    # Reserve the exact visual argument so R cannot treat it as an
    # abbreviation of fill_mode before ... is evaluated.
    signature <- sys.function()
    formals(signature) <- c(as.list(formals(signature)), alist(fill = ))
    call <- match.call(signature, call, envir = parent.frame())
    if (is.null(call[["fill_mode"]])) call[["fill_mode"]] <- "solid"
    return(eval(call, parent.frame()))
  }
  fusion_controls <- c(if (!missing(gap)) "gap", if (!missing(avoid)) "avoid",
    if (!missing(avoid_strength)) "avoid_strength", if (!missing(fill_mode) && fill_mode != "solid") "fill_mode")
  ggchord_check_argument_names(sys.call(), sys.function(), dots = "fill")
  caller <- "geom_link_ribbon()"
  if (!is.null(space)) space <- ggchord_match_choice(space, c("source", "column"), "space")
  fill_mode <- ggchord_match_arg(fill_mode, c("solid", "endpoint"))
  declared <- !missing(position)
  position <- ggchord_as_feature_position(position, caller, allowed = "link_endpoints")
  dots <- ggchord_colour_dots(list(...), caller)
  gap <- ggchord_physical_mm(gap, "geom_link_ribbon(): gap", TRUE)
  avoid <- ggchord_match_arg(avoid, c("none", "smooth"))
  if (!is.numeric(avoid_strength) || length(avoid_strength) != 1L ||
      !is.finite(avoid_strength) || avoid_strength < 0 || avoid_strength > 1)
    ggchord_stop(caller, ": avoid_strength must be a number from 0 to 1")
  controls <- ggchord_link_route(route, dots, caller)
  dots <- controls$dots
  controls$dots <- NULL
  tip <- ggchord_match_arg(dots$tip %||% "none", c("none", "from", "to", "both"))
  if (tip == "none" && "tip_length" %in% names(dots))
    ggchord_stop(caller, ": tip_length requires a tip")
  tip_length <- ggchord_physical_mm(dots$tip_length %||% 2, "tip_length", TRUE)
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
    link_branch_fraction = .15, source_stat = parameters$stat, grid_ribbon_space = space)
  layer <- ggchord_capture_layer_input(layer, data, mapping,
    c("qaccver", "qstart", "qend", "saccver", "sstart", "send",
      "qstrand", "sstrand", "direction"))
  layer$ggchord_params$fusion_controls <- union(fusion_controls,
    intersect(c("tip", "tip_length"), names(list(...))))
  if (!is.null(special$stat)) layer <- ggchord_apply_ribbon_stat(layer, special)
  layer
}

# Rendering hooks used during layer assembly. Ribbons use the standard
# aesthetic dictionary in both endpoint and solid modes.
ggchord_inherit_ribbon_linetype <- function(layer, mapping) layer
