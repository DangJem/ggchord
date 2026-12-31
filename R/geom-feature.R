# geom-feature.R - generic feature layer (v0.9.0)

GeomChordFeatureBase <- ggproto(
  "GeomChordFeatureBase", ggplot2::GeomPolygon
)
feature_polygon_geom <- GeomChordFeatureBase

ggchord_check_feature_bounds <- function(data, lengths) {
  limit <- unname(lengths[as.character(data$seq_id)])
  if (any(data$start < 0 | data$end < 0 | data$start > limit | data$end > limit, na.rm = TRUE))
    ggchord_stop("geom_feature(): intervals extend outside their reference")
}

feature_geom_defaults <- feature_polygon_geom$default_aes
feature_geom_defaults$colour <- "#353A3E"
feature_geom_defaults$linewidth <- .25
feature_geom_defaults$shape <- NA_character_
feature_geom_defaults$feature_shape <- "arrow_block"
feature_geom_defaults$.panel_shape <- NA_character_
feature_geom_defaults$.component <- "polygon"
feature_geom_defaults$.shape_spec <- NA_character_
feature_geom_defaults$.shape_part <- NA_character_
feature_geom_defaults$.shape_paint <- NA_character_
feature_geom <- ggproto(
  "GeomChordFeature", feature_polygon_geom,
  default_aes = feature_geom_defaults,
  extra_params = c(
    "na.rm", "segment_boundaries", "boundary_colour",
    "boundary_linewidth", "boundary_linetype", "adaptive_outline", "arrow_key",
    "body_style_explicit"
  ),
  draw_key = function(data, params, size) {
    key_glyph_feature(data, params, size)
  },
  draw_panel = function(data, panel_params, coord, na.rm = FALSE,
                        segment_boundaries = TRUE,
                        boundary_colour = "#666666",
                        boundary_linewidth = .25,
                        boundary_linetype = "22",
                        adaptive_outline = TRUE, arrow_key = NULL,
                        body_style_explicit = character()) {
    boundary_colour <- boundary_colour %||% (data$colour[1L] %||% "black")
    component <- data$.component %||% rep("polygon", nrow(data))
    polygons <- data[is.na(component) | component %in% "polygon", , drop = FALSE]
    boundaries <- data[component == "boundary", , drop = FALSE]
    points <- data[component == "point", , drop = FALSE]
    grobs <- list()
    if (nrow(polygons)) {
      roles <- polygons$.shape_part %||% rep("body", nrow(polygons))
      roles[is.na(roles)] <- "body"
      paint <- polygons$.shape_paint %||% rep("full", nrow(polygons))
      paint[is.na(paint)] <- "full"
      shape <- polygons$.panel_shape
      if (isTRUE(adaptive_outline)) {
        small <- shape %in% c(
          "diamond",
          "chevron", "lollipop"
        )
        polygons$linewidth[small] <- pmin(polygons$linewidth[small], .18)
      }
      line_only <- shape %in% "capped_line"
      line_only <- line_only & (is.na(polygons$.shape_part) | !"fill" %in% body_style_explicit)
      polygons$fill[line_only] <- polygons$colour[line_only]
      polygons <- ggchord_shape_part_styles(polygons, polygons$.shape_spec, roles, body_style_explicit)
      stems <- shape %in% "lollipop" & roles == "body"
      polygons$fill[stems] <- polygons$colour[stems]
      polygons$colour[paint == "fill"] <- NA
      polygons$fill[paint == "outline"] <- NA
      paths <- polygons[paint == "path", , drop = FALSE]
      if (any(paint != "path")) grobs[[length(grobs) + 1L]] <- ggplot2::GeomPolygon$draw_panel(
        polygons[paint != "path", , drop = FALSE], panel_params, coord
      )
      if (nrow(paths))
        grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
          paths, panel_params, coord, lineend = "round", linejoin = "round", na.rm = na.rm)
    }
    if (isTRUE(segment_boundaries) && nrow(boundaries)) {
      boundaries$colour <- boundary_colour
      boundaries$linewidth <- boundary_linewidth
      boundaries$linetype <- boundary_linetype
      if ("boundary_linetype" %in% names(boundaries)) {
        explicit <- !is.na(boundaries$boundary_linetype) &
          nzchar(as.character(boundaries$boundary_linetype))
        boundaries$linetype[explicit] <-
          as.character(boundaries$boundary_linetype[explicit])
      }
      if ("boundary_draw_linetype" %in% names(boundaries)) {
        draw_style <- !is.na(boundaries$boundary_draw_linetype) &
          nzchar(as.character(boundaries$boundary_draw_linetype))
        boundaries$linetype[draw_style] <-
          as.character(boundaries$boundary_draw_linetype[draw_style])
      }
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
        boundaries, panel_params, coord, lineend = "butt",
        linejoin = "round", na.rm = na.rm
      )
    }
    if (nrow(points)) {
      if (isTRUE(adaptive_outline)) points$linewidth <- pmax(points$linewidth, .55)
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPath$draw_panel(
        points, panel_params, coord, lineend = "butt", linejoin = "round",
        na.rm = na.rm
      )
    }
    do.call(grobTree, grobs)
  }
)

#' Normalize common and mapped feature roles once at build time
#' @noRd
ggchord_feature_data <- function(data, fixed_shape = "block",
                                 expand_segments = TRUE) {
  ggchord_require_columns(data, c("seq_id", "start", "end"), "geom_feature()")
  if (!"strand" %in% names(data)) data$strand <- rep(".", nrow(data))
  for (coordinate in c("start", "end")) {
    if (is.factor(data[[coordinate]]))
      data[[coordinate]] <- as.character(data[[coordinate]])
    data[[coordinate]] <- suppressWarnings(as.numeric(data[[coordinate]]))
  }
  dom_attr <- attr(data, "ggchord_domain_map", exact = TRUE)
  is_pt_row <- if (!is.null(dom_attr)) {
    ggchord_cell_width(data$seq_id, dom_attr) == 0
  } else if ("domain_type" %in% names(data)) {
    ggchord_is_point_domain(data$domain_type)
  } else {
    rep(isTRUE(attr(data, "ggchord_continuous_domain")), nrow(data))
  }
  bad_coord <- !is.finite(data$start) | !is.finite(data$end) | data$end < data$start |
    ifelse(
      is_pt_row,
      data$start < 0,
      data$start < 1 | data$start != trunc(data$start) | data$end != trunc(data$end)
    )
  if (any(bad_coord)) {
    if (any(is_pt_row[bad_coord])) {
      ggchord_stop("geom_feature(): start and end must be ordered, nonnegative finite coordinates")
    }
    ggchord_stop("geom_feature(): start and end must be ordered, positive integers")
  }
  if (isTRUE(expand_segments)) data <- ggchord_expand_feature_segments(data)
  out <- as.data.frame(data, stringsAsFactors = FALSE)
  out$seq_id <- as.character(out$seq_id)
  out$strand <- as.character(out$strand)
  out$strand[is.na(out$strand)] <- "."
  if (any(!out$strand %in% c("+", "-", "+/-", ".")))
    ggchord_stop("geom_feature(): strand must be '+', '-', '+/-' or '.'")
  out$.feature_biological_strand <- out$strand
  # The renderer walks both neutral and bidirectional intervals in source
  # order. Placement and arrow heads use the separate biological strand.
  out$strand[out$strand %in% c(".", "+/-")] <- "+"
  out$anno <- rep(NA_character_, nrow(out))
  out$.feature_shape_raw <- if (is.null(fixed_shape)) {
    out$feature_shape
  } else rep(fixed_shape, nrow(out))
  out
}

ggchord_units_per_mm <- function(axis = NULL) {
  units <- ggchord_render_context()$units_per_mm
  if (!is.null(axis)) units <- units[axis]
  units <- units[is.finite(units) & units > 0]
  if (length(units)) max(units) else .35 / 25.4
}

ggchord_geometry_parameter <- function(value, seqs, chord, field, default, strands = FALSE) {
  instances <- chord$complete_display_instances %||% chord$display_instances
  ids <- chord$complete_display_order %||% instances$key %||% chord$complete_reference_ids %||% seqs
  if (setequal(ids, seqs)) ids <- seqs
  if (anyDuplicated(names(value))) ggchord_stop("Repeated ", field, " keys")
  # Plain +/- keys refer to biological strands. A list keeps its outer
  # reference keys, even when a reference itself is named '+' or '-'.
  strand_pair <- strands && !is.list(value) && length(names(value)) &&
    all(names(value) %in% c("+", "-"))
  scoped <- is.list(value) && length(names(value)) && all(names(value) %in% c("source", "instance"))
  if (scoped && is.null(instances) && !all(names(value) %in% ids)) {
    # With a single displayed copy its instance and reference have the same ID.
    instances <- data.frame(seq_id = ids, instance_id = ids, key = ids)
  }
  if (!strand_pair && !is.null(instances)) value <- ggchord_instance_param(value, instances)
  if (!strands) {
    if (is.list(value) && any(vapply(value, function(x) length(names(x)) > 0L, logical(1))))
      ggchord_stop(field, ": each reference or instance takes a single value without strand keys")
    return(process_sequence_param(value, ids, field, default)[seqs])
  }
  if (is.list(value)) value <- lapply(value, function(x) {
    if (anyDuplicated(names(x))) ggchord_stop("Repeated ", field, " keys")
    if (length(x) == 1L && is.null(names(x))) rep(x, 2L) else x
  })
  process_gene_param(value, ids, field, default)[seqs]
}

ggchord_identity_stat <- function(stat) {
  identical(stat, "identity") || inherits(stat, "StatIdentity")
}

# Split source Stat parameters from those used by the geometry renderer.
ggchord_split_source_stat <- function(stat, dots, geom) {
  if (ggchord_identity_stat(stat)) return(list(geom = dots))
  if (!inherits(stat, "Stat")) {
    stat <- layer(geom = "blank", stat = stat, position = "identity")$stat
  }
  stat_keys <- intersect(names(dots), stat$parameters(TRUE))
  list(stat = list(stat = stat, params = dots[stat_keys]),
    geom = dots[setdiff(names(dots), stat_keys)])
}

# Only user aesthetics available before the source Stat can define default groups.
ggchord_feature_stat_group <- function(layer, input, data) {
  mapping <- layer$ggchord_input_mapping
  defaults <- layer$ggchord_params$style_defaults
  fixed <- setdiff(names(layer$aes_params), names(defaults)[defaults])
  if ("feature_fill" %in% fixed) fixed <- c(fixed, "fill")
  visual <- setdiff(names(mapping), c(layer$ggchord_role_aes, ggchord_position_controls, fixed, "label", "PANEL"))
  values <- lapply(mapping[visual], function(q) {
    start <- ggchord_start_mapping(q)
    if (!is_quosure(start)) return(start)
    env <- get_env(start)
    fields <- ggchord_visual_fields(get_expr(start), env)
    external <- setdiff(fields, names(input))
    # A mapping may refer to projected geometry, which does not exist here.
    if (!all(vapply(external[!is.na(external)], exists, logical(1),
        envir = env, inherits = TRUE))) return(NULL)
    eval_tidy(start, input)
  })
  if ("feature_shape" %in% names(mapping)) values$shape <- data$feature_shape
  groups <- Filter(function(x) is.factor(x) || is.character(x) || is.logical(x), values)
  if (!length(groups)) return(NULL)
  ids <- lapply(groups, function(x) {
    if (!length(x) %in% c(1L, nrow(data)))
      ggchord_stop(ggchord_layer_input_context(layer), ": grouped aesthetics must be scalar or supply one value per input row")
    match(rep_len(x, nrow(data)), unique(x))
  })
  key <- do.call(paste, c(unname(ids), sep = ":"))
  match(key, unique(key))
}

# A domain Stat receives source roles and source-row membership.
ggchord_run_source_stat <- function(data, specification, roles, caller, facet, layer) {
  if (is.null(specification) || !nrow(data)) return(data)
  stat <- specification$stat
  data$source_row <- seq_len(nrow(data))
  data$group <- data$group %||% rep(-1L, nrow(data))
  params <- c(specification$params, list(na.rm = isTRUE(layer$geom_params$na.rm)))
  members <- ggchord_source_stat_members(data, facet, layer)
  if (is.null(members)) {
    data$PANEL <- rep.int(1L, nrow(data))
  } else {
    data <- data[members$.ggchord_input_index, , drop = FALSE]
    data$PANEL <- as.integer(members$PANEL)
    for (key in facet$keys) data[[key]] <- facet$panels[[key]][data$PANEL]
  }
  params <- stat$setup_params(data, params)
  data <- stat$setup_data(data, params)
  needed <- Filter(function(role) !any(strsplit(role, "|", fixed = TRUE)[[1L]] %in% names(data)),
    stat$required_aes)
  if (length(needed)) ggchord_stop(caller, ": Stat requires ", paste(needed, collapse = ", "))
  param_names <- stat$parameters()
  compute <- function(part) {
    if (!nrow(part)) return(part)
    axes <- list(x = scale_x_continuous(), y = scale_y_continuous())
    for (axis in intersect(c("x", "y"), names(part))) {
      value <- part[[axis]]
      if (is.character(value) || is.factor(value) || is.logical(value))
        axes[[axis]] <- if (axis == "x") ggplot2::scale_x_discrete() else ggplot2::scale_y_discrete()
      axes[[axis]]$train(value)
    }
    computed <- do.call(stat$compute_panel, c(list(data = part, scales = axes),
      params[intersect(names(params), param_names)]))
    if (!is.data.frame(computed)) ggchord_stop(caller, ": Stat must return a data frame")
    if (identical(layer$ggchord_type, "gene_poly") && !nrow(computed)) {
      missing <- setdiff(intersect(c(roles, "source_row", "PANEL"), names(part)), names(computed))
      computed[missing] <- part[FALSE, missing, drop = FALSE]
    }
    ggchord_require_columns(computed, setdiff(roles, "group"), caller)
    if (is.null(computed$source_members)) {
      source <- computed$source_rows
      if (is.null(source) && !is.null(computed$source_row))
        source <- lapply(computed$source_row, function(i) if (!is.na(i)) i)
      if (!is.null(source))
        computed$source_members <- I(source)
    }
    computed
  }
  if (is.null(members)) return(compute(data))
  panels <- facet$panels
  ggchord_rbind_fill(lapply(seq_len(nrow(panels)), function(i) {
    out <- compute(data[data$PANEL == i, , drop = FALSE])
    out$PANEL <- out$.ggchord_stat_panel <- rep.int(i, nrow(out))
    for (key in facet$keys) out[[key]] <- rep(panels[[key]][i], nrow(out))
    out
  }))
}

ggchord_feature_layer <- function(mapping, data, shape, fixed_shape, thickness,
    stat, position, dots, na.rm, show.legend, inherit.aes, id,
    feature_role = "feature") {
  caller <- "geom_feature()"
  spec <- ggchord_parse_feature_shape(shape)
  if (!spec$name %in% ggchord_feature_shapes)
    ggchord_stop(caller, ": unknown interval shape ", spec$name)
  thickness <- ggchord_physical_mm(thickness, "thickness", nonnegative = TRUE)
  if (any(unlist(thickness, use.names = FALSE) <= 0))
    ggchord_stop(caller, ": thickness must be positive")
  if (!is_waiver(position)) position <- ggchord_as_feature_position(position, caller,
    setdiff(ggchord_position_names, c("site_spread", "link_endpoints")))
  dots <- ggchord_colour_dots(dots, caller)
  boundary_args <- c("boundary_colour", "boundary_linewidth", "boundary_linetype")
  custom <- c("unknown_strand", "segment_boundaries", boundary_args)
  if (length(intersect(boundary_args, names(dots))) &&
      !isTRUE(dots[["segment_boundaries"]]))
    ggchord_stop(caller, ": boundary styles require segment_boundaries = TRUE")
  unknown <- ggchord_match_arg(dots[["unknown_strand"]] %||% "undirected", c("undirected", "error"))
  geom_dots <- dots[setdiff(names(dots), custom)]
  ggchord_check_geom_params(geom_dots, feature_geom, caller, "identity", stat)
  geom_params <- ggchord_split_source_stat(stat, geom_dots, feature_geom)
  mapping <- ggchord_local_mapping(mapping, ggchord_slots$geom_gene, caller)
  ggchord_fixed_conflict(mapping, c(names(geom_dots), if (fixed_shape) "shape"), caller)
  shape_mapped <- "shape" %in% names(mapping)
  if (shape_mapped) names(mapping)[names(mapping) == "shape"] <- "feature_shape"
  # The panel needs the resolved glyph even when shape is fixed and no
  # public shape scale is trained.
  key_thickness <- stats::median(unlist(thickness, use.names = FALSE))
  layer <- ggplot2::layer(
    data = data.frame(x = numeric(), y = numeric(), group = integer()),
    mapping = aes(x = x, y = y, group = group, .panel_shape = I(feature_shape),
      .shape_spec = I(.shape_spec), .shape_part = I(.shape_part),
      .shape_paint = I(.shape_paint), .component = I(.component)),
    stat = "identity", geom = feature_geom, position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes, check.param = FALSE,
    params = c(list(na.rm = na.rm,
      segment_boundaries = isTRUE(dots[["segment_boundaries"]]),
      boundary_colour = dots[["boundary_colour"]],
      boundary_linewidth = dots[["boundary_linewidth"]] %||% 0.3,
      boundary_linetype = dots[["boundary_linetype"]] %||% 1,
      adaptive_outline = is.null(dots[["linewidth"]]),
      arrow_key = list(shape = shape, thickness = key_thickness)), geom_params$geom)
  )
  layer$ggchord_type <- "gene_poly"
  layer$ggchord_params <- list(
    type = "gene", id = id, is_feature = TRUE,
    style_defaults = c(feature_shape = !fixed_shape),
    feature_mm = thickness, physical_layout = TRUE,
    unknown_strand = unknown, feature_position = position,
    gene_color_scheme = "manual", feature_role = feature_role,
    feature_shape_mapped = shape_mapped,
    feature_shape = shape, user_feature_fill = TRUE,
    feature_fill_mapping = mapping$fill, feature_fill_fixed = dots[["fill"]],
    source_stat = geom_params$stat
  )
  layer <- ggchord_capture_layer_input(layer, data, mapping,
    c("seq_id", "start", "end", "strand", "feature_shape",
      "feature_id", "entity_id", "pair_member", "ring_id", "instance_id"))
  if (shape_mapped) layer$mapping$shape <- as.name(".feature_shape_raw")
  layer$ggchord_input_transform <- function(x)
    ggchord_feature_data(x, fixed_shape = if (shape_mapped) NULL else shape)
  layer$ggchord_obstacle_provider <- ggchord_entity_obstacles
  layer
}

#' Draw sequence features
#'
#' Features have a dark 0.25 mm outline by default. Compact symbols use a
#' finer outline unless a linewidth is set or mapped.
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param geom Select interval, site or cuts. Auto resolves mapped roles after inheritance.
#' @param coord_space Interpret positions in source cells or grid columns.
#' @param location_type Cell anchor for points or interval endpoints.
#' @param size Physical symbol size for sites and cuts.
#' @param side,gap Placement side and clearance for marks.
#' @param anchor Endpoint selection for interval cleavage events.
#' @param pair_member Member selection for paired references.
#' @param unknown_cut Handling of missing cleavage positions.
#' @param shape A preset name or [shape_spec()] specification for the
#'   chosen location. Omit it to map interval
#'   categories with `aes(shape = ...)` and [ggplot2::scale_shape_manual()],
#'   or to use the default listed below. A fixed shape takes priority over
#'   the mapping.
#' @param thickness Interval thickness in mm or absolute grid units. Named values select
#'   references or biological strands, e.g. `c("+" = 2, "-" = 5)`. A missing
#'   strand uses 2 mm. For a site, use a single value
#'   to set the symbol size, as with the `size` argument to [geom_site()].
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#'   A custom Stat works on source intervals. An explicit group takes priority;
#'   otherwise discrete starting visual aesthetics group the records within each panel.
#'   Device refinement reuses the source statistic from the current render.
#' @param position A local [Position][position_offset]. When omitted,
#'   the position follows the annotation role and [layout_annotations()].
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Auto uses mapped start and end for intervals, pos or boundary
#'   for sites and boundary2 for cuts. Select cuts explicitly for paired
#'   point records or for marks derived from an interval.
#' @examples
#' refs <- data.frame(chr = "A", n = 100)
#' regions <- data.frame(chr = "A", lo = 8, hi = 45)
#' ggchord() +
#'   geom_seq(aes(seq_id = chr, length = n), data = refs) +
#'   geom_feature(aes(seq_id = chr, start = lo, end = hi), data = regions) +
#'   geom_feature(aes(seq_id = chr, start = lo, end = hi), data = regions, geom = "cuts", gap = 1) +
#'   coord_collinear()
geom_feature <- function(mapping = NULL, data = NULL, stat = "identity",
    position = ggplot2::waiver(), ..., geom = "auto", location_type = NULL,
    coord_space = "auto", shape = NULL, thickness = NULL, size = NULL, anchor = NULL,
    side = NULL, gap = NULL, pair_member = NULL, unknown_cut = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (isTRUE(geom %in% c("gene", "primer")))
    ggchord_stop("Use geom_", geom, "() for that preset or geom = 'interval'")
  geom <- ggchord_match_choice(geom, c("auto", "interval", "site", "cuts"), "geom")
  n <- sum(attr(mapping, "ggchord_positions", exact = TRUE)$raw == "")
  slots <- switch(geom, cuts = ggchord_slots$geom_cuts, interval = ggchord_slots$geom_gene,
    site = ggchord_slots$geom_site, if (n >= 3L || any(c("start", "end") %in% names(mapping)))
      ggchord_slots$geom_gene else ggchord_slots$geom_site)
  mapping <- ggchord_local_mapping(mapping, slots, "geom_feature()")
  space <- ggchord_match_choice(coord_space, c("auto", "source", "column"), "coord_space")
  args <- list(stat = stat, position = position, dots = list(...), na.rm = na.rm,
    show.legend = show.legend, inherit.aes = inherit.aes, id = id,
    options = Filter(Negate(is.null), list(shape = shape, location_type = location_type,
      pair_member = pair_member, size = size, thickness = thickness, anchor = anchor,
      side = side, gap = gap, unknown_cut = unknown_cut)))
  if (geom != "auto") return(ggchord_feature_dispatch(mapping, data, geom, args, space))

  ggchord_reject_shape_dots(args$dots)
  # Inherited role mappings and data callbacks can reveal the location only
  # at build time. Keep one layer and allocate its ID when it is added.
  layer <- ggplot2::layer(geom = feature_geom, stat = "identity", position = "identity",
    data = data.frame(x = numeric(), y = numeric(), group = integer()),
    mapping = aes(x = x, y = y, group = group), inherit.aes = inherit.aes)
  layer$ggchord_type <- "annotation"
  layer$ggchord_params <- list(type = "annotation", id = id, annotation_args = args, space = space)
  ggchord_capture_layer_input(layer, data, mapping,
    c("seq_id", "start", "end", "pos", "boundary", "boundary2", "strand",
      "feature_id", "entity_id", "site_id", "pair_member", "ring_id",
      "instance_id", "cut_top", "cut_bottom"))
}

ggchord_feature_dispatch <- function(mapping, data, geom, args, space) {
  options <- args$options
  args$options <- NULL
  invalid <- intersect(names(options), switch(geom,
    interval = c("size", "side", "anchor", "gap", "unknown_cut"),
    site = c("thickness", "anchor", "unknown_cut"), cuts = "thickness"))
  if (length(invalid)) ggchord_stop("geom_feature(): ", invalid[1L], " does not apply to ", geom)
  if (geom != "interval") {
    dots <- args$dots
    args$dots <- NULL
    return(do.call(if (geom == "cuts") geom_cuts else geom_site,
      c(list(mapping = mapping, data = data, coord_space = space), args, options, dots)))
  }
  layer <- do.call(ggchord_annotation_layer, c(list(mapping = mapping, data = data,
    location = "interval", shape = options$shape, fixed_shape = !is.null(options$shape),
    thickness = options$thickness %||% 2), args))
  layer$ggchord_params$space <- space
  layer$ggchord_params$location_type <- options$location_type
  layer$ggchord_params$pair_member <- ggchord_validate_pair_member_arg(options$pair_member)
  layer
}

ggchord_annotation_layer <- function(mapping, data, location, shape, fixed_shape,
    thickness, stat, position, dots, na.rm, show.legend, inherit.aes, id,
    feature_role = "feature", fixed_size = FALSE, extra_roles = character()) {
  ggchord_reject_shape_dots(dots)
  if (location == "interval") {
    layer <- ggchord_feature_layer(mapping, data, shape %||% "block", fixed_shape,
      thickness, stat, position, dots, na.rm, show.legend, inherit.aes, id,
      feature_role)
  } else {
    allowed <- ggchord_site_location_shapes(location)
    if (!is.null(shape) && !ggchord_parse_feature_shape(shape)$name %in% allowed)
      ggchord_stop("geom_feature(): ", location, " shape must be ", paste(allowed, collapse = " or "))
    layer <- ggchord_site_layer(mapping, data, shape %||% "tick", fixed_shape,
      thickness, fixed_size, stat, position, dots, na.rm, show.legend, inherit.aes, id, location,
      extra_roles = extra_roles)
    layer$geom_params$site_key_location <- location
  }
  layer$ggchord_params$annotation_location <- location
  layer
}

ggchord_materialize_annotation <- function(layer, plot) {
  fallback <- if (!is_waiver(plot$data)) plot$data
  source <- ggchord_layer_source(layer, fallback)
  mapping <- layer$ggchord_input_mapping %||% aes()
  if (isTRUE(layer$inherit.aes)) {
    for (key in setdiff(names(plot$mapping), names(mapping))) mapping[[key]] <- plot$mapping[[key]]
  }
  roles <- names(mapping)
  interval <- any(c("start", "end") %in% roles)
  site <- any(c("pos", "boundary") %in% roles)
  if ((interval && site) || (interval && "boundary2" %in% roles))
    ggchord_stop("geom_feature(): ambiguous address, select geom explicitly")
  geom <- if ("boundary2" %in% roles) "cuts"
    else if (site) "site"
    else if (interval) "interval"
    else if (inherits(source, "ggchord_cut_df")) "cuts"
    else if (inherits(source, "ggchord_site_df")) "site"
    else "interval"
  resolved <- ggchord_feature_dispatch(layer$ggchord_input_mapping, source, geom,
    layer$ggchord_params$annotation_args, layer$ggchord_params$space)
  resolved$ggchord_layer_id <- layer$ggchord_layer_id
  resolved$ggchord_params$id <- layer$ggchord_params$id
  resolved$ggchord_params$annotation_source_key <- layer$ggchord_params$annotation_source_key
  resolved$ggchord_params$stage_capture <- layer$ggchord_params$stage_capture
  resolved
}

# A plot mapping becomes known after layer assembly. Project the standard
# shape mapping once as a source role, and train its standard Scale below.
ggchord_inherit_feature_shape <- function(layer) {
  params <- layer$ggchord_params
  if (!identical(layer$ggchord_type, "gene_poly")) return(layer)
  mapping <- layer$ggchord_input_mapping
  if (!isTRUE(params$style_defaults["feature_shape"])) {
    layer$ggchord_input_mapping$shape <- NULL
    return(layer)
  }
  if (isTRUE(params$feature_shape_mapped) || is.null(mapping$shape)) return(layer)
  layer$ggchord_input_mapping$feature_shape <- mapping$shape
  layer$ggchord_input_mapping$shape <- NULL
  layer$ggchord_params$feature_shape_mapped <- TRUE
  layer$ggchord_input_transform <- function(data) ggchord_feature_data(data, fixed_shape = NULL)
  layer$mapping$shape <- as.name(".feature_shape_raw")
  layer
}
