ggchord_link_route <- function(route, dots, caller, allow_arc = FALSE) {
  allowed <- c("curve", "straight", "shared", "radial", if (isTRUE(allow_arc)) "arc")
  route <- ggchord_match_arg(route, allowed)
  keys <- names(dots)
  if (length(dots) && (is.null(keys) || any(!nzchar(keys))))
    ggchord_stop(caller, " needs named parameters in `...`")
  if (anyDuplicated(keys))
    ggchord_stop(caller, " received duplicate parameter '", keys[anyDuplicated(keys)], "'")
  side <- ggchord_match_choice(dots[["side"]] %||% "positive", c("positive", "negative"), "side")
  if (identical(route, "arc")) {
    unused <- intersect(keys, c("curvature", "bulge", "corridor_width", "arc_scale"))
    if (length(unused)) ggchord_stop(caller, ": the arc route does not use ", unused[[1L]])
    args <- dots[!keys %in% "side"]
    return(structure(list(route = route, side = side, explicit_side = "side" %in% keys,
      dots = args), class = "ggchord_link_route"))
  }
  curvature <- dots[["curvature"]] %||% 0.5
  bulge <- dots[["bulge"]] %||% 0.2
  arc_scale <- dots[["arc_scale"]] %||% "linear"
  corridor <- ggchord_physical_mm(dots[["corridor_width"]] %||% 2, "corridor_width", TRUE)
  arc_scale <- ggchord_match_choice(arc_scale, c("linear", "sqrt", "fixed"), "arc_scale")
  if (!is.numeric(curvature) || length(curvature) != 1L || !is.finite(curvature) ||
      curvature < 0 || curvature > 1 || !is.numeric(bulge) || length(bulge) != 1L ||
      !is.finite(bulge) || bulge < 0 || length(corridor) != 1L || corridor <= 0)
    ggchord_stop(caller, ": invalid route curvature, bulge, or corridor width")
  if (route == "straight" && any(c("curvature", "bulge", "side", "arc_scale") %in% keys))
    ggchord_stop(caller, ": straight links do not use curvature, bulge, side, or arc_scale")
  if (route != "shared" && "corridor_width" %in% keys)
    ggchord_stop(caller, ": corridor_width requires route = 'shared'")
  args <- dots[!keys %in% c("curvature", "bulge", "corridor_width", "side", "arc_scale")]
  structure(list(route = route, curvature = curvature, bulge = bulge,
    explicit_bulge = "bulge" %in% keys, corridor_width = corridor,
    side = side, arc_scale = arc_scale,
    explicit_side = any(c("side", "arc_scale") %in% keys), dots = args),
    class = "ggchord_link_route")
}

#' Draw point-to-point sequence links
#' @param location_type,location_type2 Cell anchor conventions for the two endpoints.
#' @param layer,layer2 Optional layer IDs (from `id = "..."` on a feature, gene,
#'   site, or track layer) whose final laid-out element geometry anchors
#'   endpoint 1 (`seq_id`, `pos`) and/or endpoint 2 (`seq_id2`, `pos2`). Leave
#'   `NULL` to anchor directly on the sequence backbone. Element anchoring
#'   is supported on collinear and circular sequence paths; Spokes, Sankey,
#'   Grid and Matrix coordinates do not support it. Mapped identifier roles
#'   (`feature_id`, `site_id`, `entity_id` and their second-end counterparts)
#'   disambiguate elements at the requested source position; a conflicting
#'   identifier and position raise an error.
#' @param anchor,anchor2 Geometric anchor point on the resolved element when
#'   `layer` or `layer2` is supplied: `"center"`, `"positive"`, `"negative"`,
#'   `"start"`, or `"end"`. `anchor2` defaults to `anchor`. The positive
#'   and negative anchors intersect the laid-out outline at the requested
#'   source position. A missing intersection is an error.
#' @param crossing Policy for crossing intermediate rings on radial routes.
#' @param shape Link geometry preset or compatible shape specification.
#' @param arrow Optional grid arrow specification.
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position `"identity"` or [position_offset_ends()] for independent
#'   offsets along each endpoint's local reference normal.
#' @param ... Named line styles and route controls, such as `colour`, `arrow`,
#'   `curvature` for curves, or `corridor_width` in mm for a shared route.
#'   In collinear coordinates, `side` and `arc_scale` (linear, sqrt or fixed)
#'   apply to same-row arcs only. Use separate layers for cross-row links
#'   when supplying these controls.
#' @param route Choose curved or straight routes, a shared corridor where
#'   supported, or `"arc"` for pairs within a grid row. In a grid, curved
#'   and straight routes connect different rows.
#'   On a curved collinear route, an explicit positive `bulge` clears the high
#'   coordinate end of intervening rows by that fraction of the longest visible
#'   backbone. Radial curves with positive `bulge` clear intermediate spoke tips.
#' @param coord_space In [coord_grid()], use `"source"` for original sequence
#'   positions or `"column"` for original grid column IDs. Cross-row links
#'   default to `"source"`. Specify `space` for `route = "arc"`. Leave NULL
#'   for sequence paths and Fusion composition links.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @details In [coord_grid()], `seq_id` and `seq_id2` identify source
#'   sequences. For a source with multiple rows, select the intended rows
#'   with `row_id` and `row_id2`.
#'   A straight or curved route joins the facing cell edges on different
#'   rows. Linked adjacent rows get a visible gap when needed. Both endpoints
#'   must be visible in the same wrapped block. A missing cell, a filtered
#'   position or a clipped endpoint raises an error. Use identity Stat and Position.
#'   Use `route = "arc"` to pair two positions on the same row. Supply both
#'   source IDs even for a single grid row. One layer can draw arcs on several rows. Each record
#'   draws a separate arc and arcs may cross. Visible endpoints must share a
#'   wrapped block.
#' @details A shared corridor joins links with a common query endpoint and
#'   compatible styles while preserving the individual records. Spokes and
#'   Sankey support curved and straight links. For a pair of positions on the
#'   two axes of a Matrix plot with full point aesthetics, use [geom_link_point()].
#' @details On a Fusion root, provide a relationship data frame and use
#'   `panel_path` and `panel_path2`, `instance_id` and `instance_id2`, and
#'   `facet` and `facet2` as optional endpoint roles in the data or in `aes()`.
#'   Facets are named lists of facet values. Paths can be single IDs or list
#'   columns of character vectors. Omitted selectors must resolve uniquely.
#'   Fusion uses identity Stat and Position, straight or curved routes, and
#'   native visual scales. Endpoints can land on a backbone or on the facing
#'   edge of a registered character cell. Supply explicit source registration
#'   for a Grid fragment.
#' @return A ggplot2 layer for addition to a plot.
#' @details Source references are `seq_id` and `seq_id2`. Point links consume `pos` and `pos2`. Interval links and alignment segments consume closed interval endpoints on both references. Supply reliable `strand` and `strand2` or explicit relative direction when the geometry requires it.
#' @examples
#' seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
#'
#' points <- data.frame(seq_id = "A", pos = 30, seq_id2 = "B", pos2 = 45)
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_line(aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2), data = points) +
#'   coord_chord()
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = points, route = "straight",
#'     position = position_offset_ends(offset = 2, offset2 = -2)
#'   ) +
#'   coord_collinear()
#'
#' branches <- data.frame(
#'   seq_id = "A", pos = 30, seq_id2 = "B", pos2 = c(15, 45, 65)
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq_arrow() +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = branches, route = "shared", corridor_width = 2
#'   ) +
#'   coord_chord()
#'
#' aligned <- as_ggchord_alignment(c(A = "A-CGU", B = "AGCUU"), alphabet = "RNA")
#' source_pair <- data.frame(seq_id = "A", pos = 1, seq_id2 = "A", pos2 = 3)
#' column_pair <- data.frame(seq_id = "B", pos = 2, seq_id2 = "B", pos2 = 5)
#'
#' ggchord(aligned) +
#'   geom_grid() +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = source_pair, route = "arc", coord_space = "source",
#'     colour = "#187B77"
#'   ) +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = column_pair, route = "arc", coord_space = "column",
#'     colour = "#A2583B"
#'   ) +
#'   coord_grid()
#'
#' wrapped <- as_ggchord_alignment(
#'   c(A = "A-CGUACGUU", B = "AGCUUAG-CU"), alphabet = "RNA"
#' )
#' source_link <- data.frame(seq_id = "A", pos = 3, seq_id2 = "B", pos2 = 2)
#' column_link <- data.frame(seq_id = "A", pos = 7, seq_id2 = "B", pos2 = 10)
#'
#' ggchord(wrapped) +
#'   geom_grid() +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = source_link, route = "straight", coord_space = "source",
#'     colour = "#135754", linewidth = .9
#'   ) +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = column_link, route = "curve", coord_space = "column",
#'     colour = "#884726", linewidth = .9
#'   ) +
#'   layout_grid(columns_per_line = 5, gap = 9) +
#'   scale_fill_residue("RNA") +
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
#'   seq_id = "A", pos = 30, panel_path = "overview",
#'   seq_id2 = "C", pos2 = 10, panel_path2 = "detail"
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
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2,
#'         panel_path = panel_path, panel_path2 = panel_path2),
#'     data = match, route = "curve", colour = "#187B77", linewidth = .9
#'   )
#'
#' # Anchor endpoints to laid-out track and feature layers (layer / layer2)
#' chr <- as_ggchord_seq(data.frame(seq_id = "chr1", length = 1000))
#' peaks <- data.frame(seq_id = "chr1", pos = c(200, 500), score = c(14, 26))
#' genes <- data.frame(
#'   seq_id = "chr1", start = c(120, 660), end = c(320, 880),
#'   strand = c("+", "-")
#' )
#' e2g <- data.frame(seq_id = "chr1", pos = 500, seq_id2 = "chr1", pos2 = 680)
#'
#' ggchord(chr) +
#'   geom_seq() +
#'   geom_track_point(
#'     aes(seq_id = seq_id, pos = pos, y = score),
#'     data = peaks, track = "sig", id = "peaks"
#'   ) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = genes, id = "genes", position = position_offset(-4)
#'   ) +
#'   geom_link_line(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
#'     data = e2g, layer = "peaks", layer2 = "genes",
#'     anchor = "center", anchor2 = "positive"
#'   ) +
#'   layout_track("sig", side = "positive", thickness = 8, gap = 4) +
#'   coord_collinear()
geom_link_line <- function(mapping = NULL, data = NULL, stat = "identity",
    position = "identity", ..., location_type = NULL, location_type2 = NULL,
    layer = NULL, layer2 = NULL, anchor = "center", anchor2 = NULL,
    route = "curve", crossing = "auto", shape = "line", arrow = NULL,
    coord_space = NULL, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE,
    id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  caller <- "geom_link_line()"
  raw_dots <- list(...)
  route_explicit <- !missing(route)
  crossing_explicit <- !missing(crossing)
  shape_explicit <- !missing(shape)
  arrow_explicit <- !missing(arrow)
  declared <- !missing(position)
  explicit_params <- c(
    if (route_explicit) "route",
    if (crossing_explicit) "crossing",
    if (shape_explicit) "shape",
    if (arrow_explicit) "arrow",
    if (declared) "position",
    intersect(names(raw_dots), c("curvature", "bulge", "side", "arc_scale",
      "corridor_width", "linewidth", "linetype"))
  )
  dots <- ggchord_colour_dots(raw_dots, caller)
  space <- coord_space
  anchor_layer <- layer
  anchor_layer2 <- layer2
  anchor_explicit <- !missing(anchor)
  if (!is.null(anchor_layer)) ggchord_check_layer_id(anchor_layer)
  if (!is.null(anchor_layer2)) ggchord_check_layer_id(anchor_layer2)
  anchor <- ggchord_match_choice(anchor, c("center", "positive", "negative", "start", "end"), "anchor")
  anchor2_resolved <- if (is.null(anchor2)) anchor else
    ggchord_match_choice(anchor2, c("center", "positive", "negative", "start", "end"), "anchor2")
  if (is.null(anchor_layer) && is.null(anchor_layer2) && (anchor_explicit || !is.null(anchor2)))
    ggchord_stop(caller, ": anchor/anchor2 require layer or layer2")
  if ((!is.null(anchor_layer) || !is.null(anchor_layer2)) && !is.null(space))
    ggchord_stop(caller, ": layer/layer2 element anchoring cannot be combined with coord_space")
  crossing <- ggchord_match_choice(crossing, c("auto", "allow", "avoid", "error"), "crossing")
  if (route != "radial" && crossing != "auto") ggchord_stop("crossing requires route = 'radial'")
  profile <- ggchord_parse_feature_shape(shape)
  if (!profile$name %in% c("line", "arrow", "capped_line")) ggchord_stop("Invalid link line shape")
  if (!is.null(arrow) && !inherits(arrow, "arrow")) ggchord_stop("arrow requires grid::arrow()")
  if (!is.null(arrow) && !is.null(profile$head_length)) ggchord_stop("Duplicate arrow head definition")
  if (profile$name == "arrow" && is.null(arrow))
    arrow <- grid::arrow(length = grid::unit(profile$head_length %||% 2, "mm"), type = "closed")
  if (!is.null(arrow)) dots$arrow <- arrow
  grid_arc <- identical(route, "arc")
  if (!is.null(space)) space <- ggchord_match_choice(space, c("source", "column"), "space")
  if (grid_arc) {
    if (is.null(space)) ggchord_stop(caller, ": an arc requires coord_space = 'source' or 'column'")
    if (!ggchord_identity_stat(stat) || !ggchord_is_data_identity(position))
      ggchord_stop(caller, ": grid arcs require identity Stat and Position")
  }
  controls <- ggchord_link_route(route, dots, caller, allow_arc = TRUE)
  dots <- controls$dots
  controls$dots <- NULL
  controls$crossing <- crossing
  controls$location_type <- ggchord_location_type(location_type)
  controls$location_type2 <- ggchord_location_type(location_type2 %||% location_type)
  position <- ggchord_as_feature_position(position, caller, allowed = "link_endpoints")
  ggchord_check_geom_params(dots, GeomChordLinkLine, caller, stat = stat)
  parameters <- ggchord_split_source_stat(stat, dots, GeomChordLinkLine)
  layer <- ggplot2::layer(
    data = data.frame(x = numeric(), y = numeric(), group = integer()),
    mapping = aes(x = x, y = y, group = group), geom = GeomChordLinkLine,
    stat = "identity", position = "identity", inherit.aes = inherit.aes,
    show.legend = show.legend, check.aes = FALSE,
    params = c(list(na.rm = na.rm), parameters$geom)
  )
  layer$ggchord_type <- "link"
  layer$ggchord_params <- list(id = id, type = "link", route = controls,
    link_type = if (controls$route == "straight") "straight" else "curve",
    link_gap = 0, link_avoid = "none", feature_position = position, position_explicit = declared,
    link_anchor_layer = anchor_layer, link_anchor_layer2 = anchor_layer2,
    link_anchor = anchor, link_anchor2 = anchor2_resolved,
    physical_layout = ggchord_local_position(position) || controls$route == "shared",
    link_branch = if (controls$route == "shared") "query" else "none",
    link_branch_fraction = 0.15, source_stat = parameters$stat,
    grid_arc_space = if (grid_arc) space, grid_link_space = if (!grid_arc) space,
    explicit_params = explicit_params)
  ggchord_capture_layer_input(layer, data, mapping,
    c("seq_id", "seq_id2", "pos", "pos2", "row_id", "row_id2",
      "feature_id", "feature_id2", "site_id", "site_id2",
      "entity_id", "entity_id2",
      "strand", "strand2", "direction", ggchord_fusion_link_roles))
}

GeomChordLinkLine <- ggproto("GeomChordLinkLine", ggplot2::GeomPath,
  rename_size = FALSE,
  default_aes = ggplot2::aes(colour = "grey40", alpha = 1, linewidth = .5, linetype = 1),
  draw_panel = function(data, panel_params, coord, arrow = NULL, lineend = "round",
                        linejoin = "round", linemitre = 10, na.rm = FALSE) {
    for (nm in c("colour", "alpha", "linewidth", "linetype")) data[[nm]] <- data[[nm]] %||% data[[paste0("link_", nm)]]
    if (".arrow_first" %in% names(data)) {
      pieces <- lapply(split(data, data$group), function(d) {
        ar <- arrow
        if (!is.null(ar)) {
          first <- d$.arrow_first[1] && ar$ends %in% c(1,3)
          last <- d$.arrow_last[1] && ar$ends %in% c(2,3)
          if (!first && !last) ar <- NULL else ar$ends <- if (first && last) 3L else if (first) 1L else 2L
        }
        ggplot2::GeomPath$draw_panel(d, panel_params, coord, arrow=ar,
          lineend=lineend,linejoin=linejoin,linemitre=linemitre,na.rm=na.rm)
      })
      return(do.call(grobTree,pieces))
    }
    ggplot2::GeomPath$draw_panel(data, panel_params, coord, arrow = arrow,
      lineend = lineend, linejoin = linejoin, linemitre = linemitre, na.rm = na.rm)
  },
  draw_key = function(data, params, size) {
    for (nm in c("colour", "alpha", "linewidth", "linetype")) data[[nm]] <- data[[nm]] %||% data[[paste0("link_", nm)]]
    ggplot2::draw_key_path(data, params, size)
  })

ggchord_rotate_points <- function(x, degrees) {
  a <- degrees * pi / 180
  cbind(x[, 1] * cos(a) - x[, 2] * sin(a), x[, 1] * sin(a) + x[, 2] * cos(a))
}

ggchord_link_controls <- function(control, row, fallback) {
  cp <- if (is.list(control)) control[[min(row, length(control))]] else control
  if (is.list(cp)) cp <- unlist(cp, use.names = FALSE)
  if (is.null(cp)) return(list(fallback, fallback))
  if (!is.numeric(cp) || !length(cp) %in% c(2L, 4L) || any(!is.finite(cp)))
    ggchord_stop("link_ctrl_point must contain two or four finite numbers per link")
  list(cp[1:2], if (length(cp) == 2L) cp else cp[3:4])
}

# A vector or a one-element list applies to every row. A shorter list extends
# its last entry, as it does when rendering the unsliced layer.
ggchord_link_control_rows <- function(control, rows) {
  if (is.list(control) && !inherits(control, "ggchord_link_route") && length(control) > 1L) control[pmin(rows, length(control))]
  else control
}

ggchord_connection_offsets <- function(params, sequences, instances = NULL,
                                       complete_instances = instances,
                                       complete_sequences = sequences) {
  position <- params$feature_position
  data <- data.frame(seq_id = sequences)
  layout <- list(display_instances = instances, complete_display_instances = complete_instances,
    complete_reference_ids = complete_sequences)
  resolve <- function(field) {
    if (!identical(position$strategy, "link_endpoints"))
      return(setNames(rep(0, length(sequences)), sequences))
    setNames(ggchord_position_values(position, field, data, layout), sequences)
  }
  list(query = resolve("query_offset"), subject = resolve("subject_offset"))
}

ggchord_interval_front <- function(start, end, location_type = c("start", "end"),
                                   continuous = FALSE, flip = FALSE) {
  pts <- if (isTRUE(continuous)) {
    c(start, end)
  } else if (start <= end) {
    ggchord_cell_edge(c(start, end), location_type)
  } else {
    rev(ggchord_cell_edge(c(end, start), location_type))
  }
  if (isTRUE(flip)) rev(pts) else pts
}

ggchord_anchor_identifier_roles <- c("feature_id", "feature_id2",
  "site_id", "site_id2", "entity_id", "entity_id2")

ggchord_extract_anchor_key <- function(data, row_idx, end_role = c("query", "subject")) {
  end_role <- match.arg(end_role)
  roles <- if (end_role == "query") {
    c(feature_id = "feature_id", site_id = "site_id", entity_id = "entity_id")
  } else {
    c(feature_id = "feature_id2", site_id = "site_id2", entity_id = "entity_id2")
  }
  present <- roles[roles %in% attr(data, "ggchord_anchor_roles", exact = TRUE)]
  if (!length(present)) return(list(role = NULL, value = NULL))
  hits <- list()
  for (canon in names(present)) {
    val <- data[[present[[canon]]]][row_idx]
    if (!is.na(val) && nzchar(as.character(val))) {
      hits[[canon]] <- as.character(val)
    }
  }
  if (!length(hits)) return(list(role = NULL, value = NULL))
  if (length(hits) > 1L) {
    ggchord_stop("geom_link_line(): supply at most one anchor identifier role (",
      paste(names(hits), collapse = ", "), ") per endpoint")
  }
  list(role = names(hits)[[1L]], value = hits[[1L]])
}

# Intersect the target's individual drawn paths with a local normal section.
# Each polygon is closed separately; open paths and points have no implicit
# closing edge. Coordinates are expressed in the normal/tangent frame.
ggchord_anchor_section <- function(along, normal, at, geometry) {
  kind <- geometry$.component %||% rep("polygon", nrow(geometry))
  kind[is.na(kind)] <- "polygon"
  group <- geometry$group %||% rep(1L, nrow(geometry))
  paths <- split(seq_along(along), interaction(group, kind, drop = TRUE))
  tol <- 64 * .Machine$double.eps * max(1, abs(along), abs(at))
  unlist(lapply(paths, function(rows) {
    a <- along[rows]; b <- normal[rows]
    hits <- b[abs(a - at) <= tol]
    if (length(rows) < 2L) return(hits)
    if (kind[rows[1L]] %in% c("polygon", "band", "track_poly", "track_area_fill")) {
      a <- c(a, a[1L]); b <- c(b, b[1L])
    }
    i <- seq_len(length(a) - 1L); j <- i + 1L
    crossing <- i[(a[i] < at & a[j] > at) | (a[i] > at & a[j] < at)]
    c(hits, b[crossing] + (at - a[crossing]) / (a[crossing + 1L] - a[crossing]) *
      (b[crossing + 1L] - b[crossing]))
  }), use.names = FALSE)
}

ggchord_resolve_layer_anchor <- function(target_id, sid, pos, anchor, loc_type,
                                         anchor_key, layout, anchor_registry,
                                         anchor_inputs, offset_mm = 0,
                                         anchor_role = NULL) {
  if (is.null(anchor_registry) || !target_id %in% names(anchor_registry))
    ggchord_stop("geom_link_line(): unknown anchor layer '", target_id, "'")
  reg_entry <- anchor_registry[[target_id]]
  inp_entry <- anchor_inputs[[target_id]]
  comp <- intersect(c("gene_poly", "track", "restriction_site", "link"), names(reg_entry))
  if (!length(comp))
    ggchord_stop("geom_link_line(): layer '", target_id, "' has no anchorable element geometry")
  comp <- comp[[1L]]
  geom_df <- reg_entry[[comp]]
  inp_df <- inp_entry[[comp]]
  if (!is.data.frame(geom_df) || !nrow(geom_df) || !is.data.frame(inp_df) || !nrow(inp_df))
    ggchord_stop("geom_link_line(): layer '", target_id, "' has no laid-out elements to anchor")
  seq_col <- as.character(inp_df$seq_id)
  in_seq <- which(seq_col == sid)
  if (!length(in_seq))
    ggchord_stop("geom_link_line(): layer '", target_id, "' has no elements on sequence '", sid, "'")
  ref <- layout$sequence_reference
  # Allow floating-point roundoff on continuous positions, without merging
  # distinct source positions by an absolute layout-independent tolerance.
  point_domain <- ggchord_cell_width(sid, ref) == 0
  tolerance <- function(value) {
    if (point_domain) 4 * .Machine$double.eps * pmax(abs(value), abs(pos)) else 0
  }
  has_interval <- all(c("start", "end") %in% names(inp_df)) &&
    any(is.finite(inp_df$start[in_seq]) & is.finite(inp_df$end[in_seq]))
  if (has_interval) {
    s_lo <- pmin(inp_df$start[in_seq], inp_df$end[in_seq])
    s_hi <- pmax(inp_df$start[in_seq], inp_df$end[in_seq])
    hits <- in_seq[is.finite(s_lo) & is.finite(s_hi) &
      pos >= s_lo - tolerance(s_lo) & pos <= s_hi + tolerance(s_hi)]
  } else if ("pos" %in% names(inp_df)) {
    p_vals <- inp_df$pos[in_seq]
    hits <- in_seq[is.finite(p_vals) & abs(p_vals - pos) <= tolerance(p_vals)]
  } else {
    ggchord_stop("geom_link_line(): layer '", target_id, "' lacks position columns for anchoring")
  }
  if (!is.null(anchor_key) && !is.na(anchor_key) && nzchar(as.character(anchor_key))) {
    key_str <- as.character(anchor_key)
    role_col <- anchor_role %||% "feature_id"
    if (!role_col %in% attr(inp_df, "ggchord_anchor_roles", exact = TRUE))
      ggchord_stop("geom_link_line(): layer '", target_id,
        "' has no mapped '", role_col, "' column; map aes(", role_col,
        " = ...) on the target layer to disambiguate anchors")
    vals <- as.character(inp_df[[role_col]][in_seq])
    identified <- in_seq[!is.na(vals) & vals == key_str]
    if (!length(identified))
      ggchord_stop("geom_link_line(): ", role_col, " '", key_str,
        "' not found in layer '", target_id, "' on sequence '", sid, "'")
    hits <- intersect(hits, identified)
    if (!length(hits)) {
      source_id <- sid
      source_pos <- pos
      seq_layout <- layout$sequence_layout
      at <- match(sid, seq_layout$seq_id)
      if (!is.na(at) && all(c("source_origin", "source_seq_id") %in% names(seq_layout))) {
        source_id <- seq_layout$source_seq_id[at]
        source_pos <- pos + (seq_layout$source_origin[at] - ggchord_local_origin(sid, ref))
      }
      instance <- if (!identical(source_id, sid)) paste0(" (display instance '", sid, "')") else ""
      ggchord_stop("geom_link_line(): ", role_col, " '", key_str,
        "' in layer '", target_id, "' does not match source position ", source_pos,
        " on sequence '", source_id, "'", instance)
    }
  }
  if (!length(hits))
    ggchord_stop("geom_link_line(): no element in layer '", target_id, "' matches ", sid,
      " at position ", pos)
  if (length(hits) > 1L)
    ggchord_stop("geom_link_line(): ambiguous anchor in layer '", target_id, "' for ", sid,
      " at position ", pos, " (", length(hits),
      " matching elements); disambiguate with aes(feature_id = ...) / aes(site_id = ...) or an unambiguous position")
  row_i <- hits[[1L]]
  g_rows <- if ("source_row" %in% names(geom_df)) {
    which(!is.na(geom_df$source_row) & geom_df$source_row == row_i)
  } else integer()
  if (!length(g_rows) && ".ggchord_source_index" %in% names(geom_df))
    g_rows <- which(!is.na(geom_df$.ggchord_source_index) & geom_df$.ggchord_source_index == row_i)
  if (!length(g_rows))
    ggchord_stop("geom_link_line(): matched element ", row_i, " in layer '", target_id,
      "' has no laid-out geometry")
  gx <- geom_df$x[g_rows]; gy <- geom_df$y[g_rows]
  ok <- is.finite(gx) & is.finite(gy)
  gx <- gx[ok]; gy <- gy[ok]
  outline <- geom_df[g_rows[ok], , drop = FALSE]
  if (!length(gx))
    ggchord_stop("geom_link_line(): matched element ", row_i, " in layer '", target_id,
      "' has non-finite geometry")
  section_edge <- function(values) {
    if (!length(values))
      ggchord_stop("geom_link_line(): requested normal does not intersect the geometry in layer '",
        target_id, "' on sequence '", sid, "' at position ", pos)
    if (anchor == "positive") max(values) else min(values)
  }
  if (isTRUE(layout$collinear)) {
    # The registry is in the horizontal local frame until final projection.
    vertical <- identical(ref$normal_axis, "x")
    along_vals <- gx
    norm_vals <- gy
    a_rng <- range(along_vals)
    n_rng <- range(norm_vals)
    pos_along <- ggchord_collinear_x(ggchord_project_pos(pos, sid, ref, loc_type %||% "center"), sid, ref)
    along_pt <- if (anchor == "center") {
      mean(a_rng)
    } else if (anchor %in% c("positive", "negative")) {
      pos_along
    } else if (anchor == "start") {
      if (has_interval) {
        s_a <- ggchord_collinear_x(ggchord_project_pos(inp_df$start[row_i], sid, ref, "start"), sid, ref)
        min(max(s_a, a_rng[1L]), a_rng[2L])
      } else a_rng[1L]
    } else {
      if (has_interval) {
        e_a <- ggchord_collinear_x(ggchord_project_pos(inp_df$end[row_i], sid, ref, "end"), sid, ref)
        min(max(e_a, a_rng[1L]), a_rng[2L])
      } else a_rng[2L]
    }
    norm_pt <- if (anchor %in% c("positive", "negative"))
      section_edge(ggchord_anchor_section(along_vals, norm_vals, along_pt, outline)) else mean(n_rng)
    if (is.finite(offset_mm) && offset_mm != 0) {
      units <- ggchord_units_per_mm(if (vertical) "x" else "y")
      norm_pt <- norm_pt + offset_mm * units
    }
    c(along_pt, norm_pt)
  } else if (anchor %in% c("positive", "negative")) {
    position <- ggchord_project_pos(pos, sid, ref, loc_type %||% "center")
    frame <- ggchord_track_frame(position, sid, layout)
    base <- as.numeric(frame$base[1L, ]); normal <- as.numeric(frame$normal[1L, ])
    normal <- normal / sqrt(sum(normal^2))
    tangent <- c(-normal[2L], normal[1L])
    delta <- sweep(cbind(gx, gy), 2L, base, "-")
    values <- ggchord_anchor_section(as.vector(delta %*% tangent),
      as.vector(delta %*% normal), 0, outline)
    if (isTRUE(ref$refs[[sid]]$circle)) values <- values[values >= -sqrt(sum(base^2))]
    edge <- section_edge(values)
    if (is.finite(offset_mm) && offset_mm != 0)
      edge <- edge + offset_mm * ggchord_track_units(matrix(normal, nrow = 1L), layout)
    base + edge * normal
  } else {
    r_vals <- sqrt(gx^2 + gy^2)
    r_rng <- range(r_vals)
    if (anchor == "center" && length(gx) == 1L) {
      pt <- c(gx[1L], gy[1L])
    } else {
      ang_pos <- if (anchor == "start" && has_interval) {
        ggchord_project_pos(inp_df$start[row_i], sid, ref, "start")
      } else if (anchor == "end" && has_interval) {
        ggchord_project_pos(inp_df$end[row_i], sid, ref, "end")
      } else if (anchor == "center" && has_interval) {
        iv <- ggchord_project_interval(inp_df$start[row_i], inp_df$end[row_i], sid, ref)
        mean(c(iv$start, iv$end))
      } else {
        ggchord_project_pos(pos, sid, ref, loc_type %||% "center")
      }
      base_pt <- ggchord_track_point(ang_pos, sid, 0, 0, layout)[1L, ]
      theta <- atan2(base_pt[2L], base_pt[1L])
      r_pt <- mean(r_rng)
      pt <- c(r_pt * cos(theta), r_pt * sin(theta))
    }
    if (is.finite(offset_mm) && offset_mm != 0) {
      r_cur <- sqrt(sum(pt^2))
      if (r_cur > 0) {
        units <- ggchord_units_per_mm("radial")
        pt <- pt * ((r_cur + offset_mm * units) / r_cur)
      }
    }
    pt
  }
}

ggchord_link_geometry <- function(data, params, layout, anchor_registry = NULL,
                                  anchor_inputs = NULL) {
  if (is.null(data)) ggchord_stop("geom_link_line(): supply data with seq_id/seq_id2/pos/pos2")
  ggchord_require_columns(data, c("seq_id", "seq_id2", "pos", "pos2"), "geom_link_line()")
  ggchord_validate_position_controls(data, character(), "geom_link_line()")
  ref <- layout$sequence_reference
  rows <- which(data$seq_id %in% names(ref$lens) & data$seq_id2 %in% names(ref$lens))
  for (pair in list(c("seq_id", "pos"), c("seq_id2", "pos2"))) {
    ids <- as.character(data[[pair[1]]][rows]); pos <- data[[pair[2]]][rows]
    min_pos <- ggchord_local_origin(ids, ref)
    if (!is.numeric(pos) || any(!is.finite(pos)) || any(pos < min_pos | pos > ref$lens[ids]))
      ggchord_stop("geom_link_line(): positions must be finite and within sequence length")
  }
  if (isTRUE(layout$collinear)) {
    if (identical(params$route$route, "radial")) ggchord_stop("Radial links require Circular rings")
    return(ggchord_collinear_link_geometry(data, params, layout, rows,
      anchor_registry = anchor_registry, anchor_inputs = anchor_inputs))
  }
  if (isTRUE(params$route$explicit_side)) {
    ggchord_stop("geom_link_line(): side and arc_scale apply to same-row arcs in coord_collinear() (and side in coord_grid(route = 'arc'))")
  }
  offsets <- ggchord_connection_offsets(params, layout$seqs, layout$display_instances,
    layout$complete_display_instances, layout$complete_reference_ids)
  endpoints <- function(ids, positions, end) {
    xy <- matrix(NA_real_, nrow = length(ids), ncol = 2L)
    target_layer <- if (end == "query") params$link_anchor_layer else params$link_anchor_layer2
    anchor_mode <- if (end == "query") params$link_anchor else params$link_anchor2
    type <- if (end == "query") params$route$location_type else params$route$location_type2
    if (!is.null(target_layer)) {
      for (k in seq_along(ids)) {
        ak <- ggchord_extract_anchor_key(data, rows[k], end)
        xy[k, ] <- ggchord_resolve_layer_anchor(
          target_id = target_layer, sid = ids[k], pos = positions[k],
          anchor = anchor_mode %||% "center", loc_type = type,
          anchor_key = ak$value, anchor_role = ak$role,
          layout = layout, anchor_registry = anchor_registry,
          anchor_inputs = anchor_inputs, offset_mm = offsets[[end]][[ids[k]]]
        )
      }
      return(xy)
    }
    for (id in unique(ids)) {
      at <- which(ids == id)
      gap <- 0
      if (is.null(params$link_gap) && params$link_avoid != "none") {
        gap <- vapply(positions[at], ggchord_gap_profile, numeric(1),
          id = id, obstacles = layout$obstacles, avoid = params$link_avoid, close_gap = gap)
      }
      xy[at, ] <- ggchord_track_point(ggchord_project_pos(positions[at], id, ref, type %||% "center"), id, gap, offsets[[end]][[id]], layout)
    }
    xy
  }
  query <- endpoints(as.character(data$seq_id[rows]), data$pos[rows], "query")
  subject <- endpoints(as.character(data$seq_id2[rows]), data$pos2[rows], "subject")
  out <- lapply(seq_along(rows), function(j) {
    i <- rows[j]
    q <- query[j, ]; s <- subject[j, ]
    curvature <- params$route$curvature %||% .5
    cp <- (q + s) * (1 - curvature) / 2
    radial <- identical(params$route$route, "radial")
    if (radial && (!isTRUE(layout$circular) || is.null(layout$seq_ring)))
      ggchord_stop("Radial links require a multiple-ring Circular layout")
    xy <- if (radial && layout$seq_ring[[data$seq_id[i]]] != layout$seq_ring[[data$seq_id2[i]]]) {
      ggchord_ring_connection(q, s, data$seq_id[i], data$seq_id2[i],
        layout$sequence_reference$radius, layout$sequence_reference$starts,
        layout$sequence_reference$ends, layout$seq_ring, params$route$crossing, i,
        rotation = layout$rotation %||% 0)
    } else if (params$link_type == "straight") rbind(q, s) else bezier_pts(q, s, cp, cp, n = 60)
    data.frame(x = xy[,1], y = xy[,2], group = i, source_row = i, .component = "branch")
  })
  if (!length(out)) return(data.frame(x = numeric(), y = numeric(), group = integer(), source_row = integer()))
  do.call(rbind, out)
}

ggchord_link_body_positions <- function(layout, plot) {
  layers <- Filter(function(x) (x$ggchord_type %||% "") %in% c("link", "ribbon"), plot$layers)
  records <- lapply(layers, function(layer) {
    owner <- layer$ggchord_layer_id
    type <- layer$ggchord_type
    geometry <- layout$layer_geometry[[owner]][[type]]
    if (!NROW(geometry)) return(NULL)
    input <- layout$layer_inputs[[owner]][[type]]
    position <- layer$ggchord_params$feature_position
    name <- position$strategy %||% "identity"
    explicit <- isTRUE(layer$ggchord_params$position_explicit)
    groups <- split(seq_len(nrow(geometry)), geometry$group)
    first <- vapply(groups, `[`, integer(1), 1L)
    rows <- geometry$source_row[first]
    keep <- !is.na(rows) & rows >= 1L & rows <= nrow(input)
    groups <- groups[keep]
    first <- first[keep]
    rows <- rows[keep]
    if (!length(rows)) return(NULL)
    parts <- lengths(groups)
    if (type == "ribbon") {
      nq <- geometry$.q_n[first]
      ns <- geometry$.s_n[first]
      edge <- (parts - nq - ns) / 2
      if (anyNA(edge) || any(edge < 0 | edge != trunc(edge)))
        ggchord_stop("Ribbon layer '", owner, "' has an invalid front geometry")
      q_front <- ceiling(nq / 2)
      s_front <- nq + edge + ceiling(ns / 2)
    } else {
      q_front <- rep(1L, length(parts))
      s_front <- parts
    }
    anchor <- function(vertices, index) {
      row <- vertices[index]
      c(x = geometry$x[row], y = geometry$y[row])
    }
    display <- Map(function(vertices, q, s)
      list(query = anchor(vertices, q), subject = anchor(vertices, s)), groups, q_front, s_front)
    q_ids <- as.character(input$seq_id[rows])
    s_ids <- as.character(input$seq_id2[rows])
    query <- ggchord_position_references(layout, q_ids)
    subject <- ggchord_position_references(layout, s_ids)
    source <- function(prefix, reference) {
      fields <- if (type == "link") "pos" else c("start", "end")
      values <- lapply(fields, function(field) {
        key <- ggchord_endpoint_field(prefix, field)
        original <- input[[paste0(".source_", key)]] %||%
          input[[paste0(".window_source_", key)]] %||% input[[key]]
        original[rows]
      })
      arguments <- c(list(seq_id = reference), setNames(values, fields))
      do.call(Map, c(list(f = list), arguments))
    }
    anchors <- Map(function(q, s) list(query = q, subject = s),
      source("q", query$source), source("s", subject$source))
    members <- ggchord_link_source_members(input)[rows]
    entity <- (input$link_id %||% input$source_hsp_id %||% rep(NA_character_, nrow(input)))[rows]
    missing <- which(is.na(entity))
    if (length(missing)) entity[missing] <- vapply(missing, function(i) {
      relation <- anchors[[i]]
      ggchord_annotation_key(paste(unlist(relation$query), collapse = "/"),
        paste(unlist(relation$subject), collapse = "/"), paste(members[[i]], collapse = "/"))
    }, character(1))
    instance <- ggchord_annotation_key(query$instance, subject$instance)
    offsets <- ggchord_connection_offsets(layer$ggchord_params, layout$seqs,
      layout$display_instances, layout$complete_display_instances, layout$complete_reference_ids)
    data.frame(owner_layer = owner, entity_id = as.character(entity),
      placement_unit_id = ggchord_annotation_key(owner, instance, entity),
      reference_id = ggchord_annotation_key(query$source, subject$source),
      display_instance = instance,
      query_reference_id = query$source, subject_reference_id = subject$source,
      query_display_instance = query$instance, subject_display_instance = subject$instance,
      declared_position = if (explicit) name else NA_character_,
      resolved_position = name, default_origin = if (explicit) "explicit" else "identity",
      body_region = "backbone", query_offset_mm = unname(offsets$query[q_ids]),
      subject_offset_mm = unname(offsets$subject[s_ids]), status = "placed",
      source_members = I(members), source_anchor = I(anchors), display_anchor = I(display),
      stringsAsFactors = FALSE)
  })
  ggchord_rbind_fill(records)
}

# Polar edges travel between source radii without passing through the centre.
# Intermediate-ring crossings are evaluated at the radius of each obstacle.
ggchord_ring_connection <- function(from, to, first, second, radii, starts, ends,
    rings, crossing = "auto", source_row = NA_integer_, rotation = 0, warn = TRUE) {
  if (is.null(rings) || rings[[first]] == rings[[second]]) {
    control <- (from + to) / 4
    return(bezier_pts(from, to, control, control, n = 50))
  }
  a <- sqrt(sum(from^2)); b <- sqrt(sum(to^2))
  theta <- atan2(from[2], from[1])
  delta <- (atan2(to[2], to[1]) - theta + pi) %% (2*pi) - pi
  obstacles <- which(radii > min(radii[[first]], radii[[second]]) &
    radii < max(radii[[first]], radii[[second]]))
  middle <- unique(rings[obstacles])
  path <- function(t) theta + delta * t^2 * (3 - 2*t)
  hits <- character()
  times <- c(0,1); angles <- c(theta,theta+delta)
  mod <- function(x) (x + pi) %% (2*pi) - pi
  for (id in middle) {
    rows <- which(rings == id)
    r <- radii[rows[1L]]
    f <- (r-a)/(b-a)
    angle <- path(f)
    covered <- function(x) any(vapply(rows, function(i) {
      start <- starts[i] + rotation*pi/180
      span <- ends[i] - starts[i]
      (x - start) %% (2*pi) <= span + 1e-7
    }, logical(1)))
    if (!covered(angle)) next
    if (crossing == "error") ggchord_stop("Connection row ", source_row, " crosses ring ", id)
    if (crossing %in% c("auto", "avoid")) {
      x <- seq(-pi, pi, length.out = 361L)[-361L]
      free <- x[!vapply(x, covered, logical(1))]
      if (length(free)) {
        chosen <- angle + mod(free[which.min(abs(mod(free-angle)))] - angle)
        times <- c(times, f)
        angles <- c(angles, chosen)
        next
      }
      if (crossing == "avoid")
        ggchord_stop("Connection row ", source_row, " has no available channel at ring ", id)
    }
    hits <- c(hits, id)
  }
  if (length(hits) && crossing == "auto" && warn)
    warning("Connection row ", source_row, " crosses ring(s): ", paste(hits, collapse = ", "), call. = FALSE)
  u <- seq(0,1,length.out=65L)
  angle <- if (length(times) == 2L) path(u) else {
    order <- order(times)
    t <- times[order]; z <- angles[order]
    k <- pmin(findInterval(u,t),length(t)-1L)
    f <- (u-t[k])/(t[k+1L]-t[k])
    z[k]+(z[k+1L]-z[k])*f^2*(3-2*f)
  }
  radial <- a+(b-a)*u
  xy <- cbind(radial*cos(angle),radial*sin(angle))
  xy[1L,] <- from; xy[nrow(xy),] <- to
  attr(xy, "crossed_rings") <- hits
  xy
}

# Full-contour intermediate-ring crossing check for wide ribbons (bandwidth + tips).
ggchord_ribbon_ring_crossings <- function(poly_xy, first, second, radii, starts, ends,
    rings, rotation = 0) {
  if (is.null(rings) || rings[[first]] == rings[[second]]) return(character())
  r_lo <- min(radii[[first]], radii[[second]])
  r_hi <- max(radii[[first]], radii[[second]])
  obstacles <- which(radii > r_lo + 1e-8 & radii < r_hi - 1e-8)
  if (!length(obstacles)) return(character())
  middle <- unique(rings[obstacles])
  poly_df <- data.frame(x = poly_xy[, 1L], y = poly_xy[, 2L])
  px <- poly_xy[, 1L]; py <- poly_xy[, 2L]
  n_poly <- nrow(poly_xy)
  p_next <- c(seq.int(2L, n_poly), 1L)
  rot_rad <- rotation * pi / 180
  hits <- character()
  for (id in middle) {
    rows <- which(rings == id)
    crossed <- FALSE
    for (ri in rows) {
      r <- radii[ri]
      ang <- seq(starts[ri] + rot_rad, ends[ri] + rot_rad, length.out = 49L)
      ax <- r * cos(ang); ay <- r * sin(ang)
      if (any(vapply(seq_along(ax), function(k)
          ggchord_point_in_polygon(ax[k], ay[k], poly_df), logical(1)))) {
        crossed <- TRUE
        break
      }
      for (k in seq_len(length(ax) - 1L)) {
        a0 <- c(ax[k], ay[k]); a1 <- c(ax[k + 1L], ay[k + 1L])
        for (e in seq_len(n_poly)) {
          if (ggchord_segment_intersects(a0, a1, c(px[e], py[e]), c(px[p_next[e]], py[p_next[e]]))) {
            crossed <- TRUE
            break
          }
        }
        if (crossed) break
      }
      if (crossed) break
    }
    if (crossed) hits <- c(hits, id)
  }
  hits
}
