ggchord_site_location_shapes <- function(location) {
  if (identical(location, "cut")) ggchord_shapes_at("cut") else ggchord_site_shapes
}

ggchord_site_key_spec <- function(data, params) {
  shape <- as.character(data$shape)[1L]
  if (is.na(shape)) shape <- params$site_key_shape
  spec <- ggchord_parse_feature_shape(shape)
  allowed <- ggchord_site_location_shapes(params$site_key_location)
  if (spec$name %in% allowed) spec else
    ggchord_parse_feature_shape(params$site_key_shape)
}

ggchord_site_key_shape <- function(data, params) {
  ggchord_site_key_spec(data, params)$name
}

GeomSequenceSite <- ggproto("GeomSequenceSite", ggplot2::Geom,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(colour = "black", fill = "grey70", size = 2, alpha = 1,
    linewidth = .4, linetype = 1, shape = 21, stroke = .4),
  optional_aes = c(".component", ".shape_spec", ".shape_part", ".block_size", "group"),
  extra_params = c("na.rm", "site_key_shape", "site_key_location", "body_style_explicit"),
  draw_key = function(data, params, size) {
    spec <- ggchord_site_key_spec(data, params)
    location <- params$site_key_location %||% "site"
    width <- data$size %||% 2
    cut <- identical(location, "cut")
    lollipop <- identical(spec$name, "lollipop")
    boundaries <- c(.28, .72)
    marks <- ggchord_anchor_mark(spec, location, .5, boundaries, width)
    span <- max(abs(unlist(lapply(marks, `[[`, "normal"))), width / 2)
    centre <- if (lollipop && !cut) .20 else .50
    extent <- if (cut) switch(spec$name, block = .20, lollipop = .32, .26) else
      if (lollipop) .48 else .30
    grobs <- lapply(marks, function(mark) {
      style <- ggchord_shape_part_styles(data, spec$value, mark$part, params$body_style_explicit)
      gp <- gpar(fill = scales::alpha(style$fill, style$alpha),
        col = scales::alpha(style$colour, style$alpha),
        lwd = style$linewidth * ggplot2::.pt, lty = style$linetype)
      y <- centre + extent * mark$normal / span
      if (cut && spec$name %in% c("circle", "diamond"))
        y <- y + if (mark$side == "top") .14 else -.14
      # Start both chain strokes at the centre so dash patterns rotate too.
      if (cut && spec$name == "cut" && mark$side == "bottom") y <- rev(y)
      if (mark$component == "triangle")
        return(grid::polygonGrob(mark$pos + mark$along * extent / span, y, gp = gp))
      if (mark$component == "block") {
        side <- unit(min(if (cut) .36 else .58, mark$width / min(size)), "snpc")
        return(grid::rectGrob(mark$pos, y, width = side, height = side, gp = gp))
      }
      if (mark$component %in% c("point", "diamond")) {
        style$shape <- if (mark$component == "point") 21 else 23
        style$size <- if (lollipop) min(.9 * mark$width, .31 * min(size)) else
          min(mark$width, .51 * min(size))
        point <- ggplot2::draw_key_point(style, params, size)
        point$x <- unit(mark$pos, "npc")
        point$y <- unit(y, "npc")
        return(point)
      }
      if (spec$name %in% c("lollipop", "arrow") && !is.null(spec$body_width))
        gp$lwd <- spec$body_width * ggplot2::.pt
      segmentsGrob(mark$pos, y[1L], mark$pos, y[2L], gp = gp)
    })
    if (length(grobs) == 1L) grobs[[1L]] else do.call(grobTree, grobs)
  },
  draw_panel = function(data, panel_params, coord, na.rm = FALSE,
                        body_style_explicit = character()) {
    data <- ggchord_shape_part_styles(data, data$.shape_spec, data$.shape_part, body_style_explicit)
    paths <- data[data$.component == "path", , drop = FALSE]
    for (value in unique(paths$.shape_spec)) {
      spec <- ggchord_parse_feature_shape(value)
      if (spec$name %in% c("lollipop", "arrow") && !is.null(spec$body_width))
        paths$linewidth[paths$.shape_spec == value] <- spec$body_width
    }
    points <- data[data$.component %in% c("point", "diamond"), , drop = FALSE]
    blocks <- data[data$.component == "block", , drop = FALSE]
    grobs <- list()
    if (nrow(paths)) grobs[[1L]] <- ggplot2::GeomPath$draw_panel(
      paths, panel_params, coord, lineend = "butt", na.rm = na.rm)
    arrows <- data[data$.component == "triangle", , drop = FALSE]
    if (nrow(arrows)) grobs[[length(grobs) + 1L]] <- ggplot2::GeomPolygon$draw_panel(
      arrows, panel_params, coord)
    if (nrow(points)) {
      points$shape <- ifelse(points$.component == "point", 21, 23)
      points$size <- points$.block_size
      grobs[[length(grobs) + 1L]] <- ggplot2::GeomPoint$draw_panel(
        points, panel_params, coord, na.rm = na.rm)
    }
    if (nrow(blocks)) {
      blocks <- coord$transform(blocks, panel_params)
      side <- unit(blocks$.block_size, "mm")
      grobs[[length(grobs) + 1L]] <- grid::rectGrob(blocks$x, blocks$y,
        width = side, height = side, default.units = "native", gp = gpar(
          fill = scales::alpha(blocks$fill, blocks$alpha),
          col = scales::alpha(blocks$colour, blocks$alpha),
          lwd = blocks$linewidth * ggplot2::.pt, lty = blocks$linetype))
    }
    do.call(grobTree, grobs)
  }
)

ggchord_site_layer <- function(mapping, data, shape, fixed_shape, size, fixed_size,
    stat, position, dots, na.rm, show.legend, inherit.aes, id, location,
    extra_roles = character()) {
  preset <- ggchord_parse_feature_shape(shape)$name
  size <- ggchord_physical_mm(size, "geom_site(size)", TRUE)
  if (length(size) != 1L || size <= 0) ggchord_stop("geom_site(): size must be positive")
  declared <- !is_waiver(position)
  if (!declared) position <- "identity"
  position <- ggchord_as_feature_position(position, "geom_site()",
    allowed = c("feature_offset", "site_spread"))
  dots <- ggchord_colour_dots(dots, "geom_site()")
  mapping <- ggchord_local_mapping(mapping, ggchord_slots$geom_site, "geom_site()")
  ggchord_fixed_conflict(mapping, c(if (fixed_shape) "shape", if (fixed_size) "size"), "geom_site()")
  mapped_shape <- !fixed_shape && !is.null(mapping$shape)
  if ((fixed_shape || !mapped_shape) && !inherit.aes) {
    if ("fill" %in% c(names(dots), names(mapping)) && !preset %in% ggchord_site_filled_shapes)
      ggchord_stop("geom_site(): fill is available for point, diamond, block and lollipop symbols")
    if ("unknown_cut" %in% names(dots) &&
        (location != "cut" || !preset %in% c("tick", "cut")))
      ggchord_stop("geom_site(): unknown_cut requires a cut location with shape 'tick' or 'cut'")
  }
  unknown_cut <- ggchord_match_arg(dots[["unknown_cut"]] %||% "site", c("site", "error"))
  explicit_cut <- "unknown_cut" %in% names(dots)
  dots$unknown_cut <- NULL
  if (fixed_shape) mapping$shape <- NULL
  if (fixed_size) {
    mapping$size <- NULL
    dots$size <- size
  }
  ggchord_check_geom_params(dots, GeomSequenceSite, "geom_site()", stat = stat)
  parameters <- ggchord_split_source_stat(stat, dots, GeomSequenceSite)
  layer <- ggplot2::layer(
    data = ggchord_site_empty(), mapping = aes(x = x, y = y, group = group,
      .component = I(.component), .shape_spec = I(.shape_spec),
      .shape_part = I(.shape_part), .block_size = I(.block_size)),
    geom = GeomSequenceSite, stat = "identity", position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes, check.aes = FALSE,
    params = c(list(na.rm = na.rm, site_key_shape = shape), parameters$geom)
  )
  layer$ggchord_type <- "restriction_site"
  layer$ggchord_params <- list(id = id, type = "restriction_site",
    site_shape = shape, fixed_shape = fixed_shape, site_size = size, fixed_size = fixed_size,
    unknown_cut = unknown_cut, explicit_cut = explicit_cut, feature_position = position,
    position_explicit = declared,
    physical_layout = TRUE, source_stat = parameters$stat)
  ggchord_capture_layer_input(layer, data, mapping,
    union(c("seq_id", "pos", "boundary", "feature_id", "entity_id", "site_id",
      "pair_member", "ring_id", "instance_id", "cut_top", "cut_bottom"), extra_roles))
}

#' Draw source point annotations
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Observation table or a data function. For ggchord layers, provide the required data-role columns.
#' @param shape Preset name or [shape_spec()] specification. A fixed shape takes priority over its mapping.
#' @param size Fixed symbol size in millimetres. To map size to data, use
#'   `aes(size = ...)` with a shared or [scale_for()] size scale.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param position Optional [position_offset()] or [position_spread()].
#'   Identity positions keep the symbol at its recorded residue.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details Provide `seq_id` and one-based `pos`. Use `"tick"` (default)
#' for a normal stroke, `"point"` for a circle, `"diamond"` for a diamond,
#' `"block"` for a square, or `"lollipop"` for a stem and circular head.
#' Each row marks the centre of one residue. Use `pos = 1L` to mark base 1
#' or two rows with `pos = c(1L, 2L)` to mark both centres. To shade the
#' whole span from the boundary before base 1 through the boundary after
#' base 2, use [geom_seq_region()] with `start = 1L` and `end = 2L`.
#' The lollipop extends from `pos` in the positive normal direction. Its
#' stem length is 1.5 times `size`. Configure its head size or independently
#' style the stem and head with [shape_spec()]. [position_offset()]
#' shifts the entire mark. Map shapes with `aes(shape = ...)` and
#' [ggplot2::scale_shape_manual()].
#' @param location_type Source cell position, one of `"start"`, `"center"` or
#'   `"end"`. Intervals can specify two values. Leave unset for true boundaries.
#' @param coord_space Interpret coordinates in source or alignment column space.
#' @param pair_member Select a displayed member of a paired sequence.
#' @param side,gap Side and physical separation of the marker.
#' @examples
#' library(ggplot2)
#'
#' # Site shapes are anchored at recorded residue positions.
#' site_reference <- data.frame(
#'   seq_id = "demo", length = 2200L, seq_unit = "bp", topology = "circular"
#' )
#' site_kinds <- c("tick", "circle", "diamond", "block", "lollipop")
#' position_sites <- data.frame(
#'   seq_id = "demo",
#'   pos = c(300L, 700L, 1100L, 1500L, 1900L),
#'   kind = factor(site_kinds, levels = site_kinds),
#'   label = c("300", "700", "1100", "1500", "1900")
#' )
#' site_comparison <- ggchord(
#'   site_reference,
#'   aes(seq_id = seq_id, length = length, topology = topology)
#' ) +
#'   geom_seq(shape = "line", colour = "#89979A", show.legend = FALSE) +
#'   geom_site(
#'     aes(seq_id = seq_id, pos = pos, shape = kind),
#'     data = position_sites, id = "position_marks", size = 3, colour = "#24474A"
#'   ) +
#'   geom_site_label(aes(label = label), layer = "position_marks",
#'     label_layout = label_fixed(orientation = "horizontal", offset = 13),
#'     leader = "none", size = 3.2) +
#'   scale_shape_manual(name = "Site shape", values = stats::setNames(site_kinds, site_kinds),
#'     breaks = site_kinds, guide = guide_legend(nrow = 1)) +
#'   scale_seq_continuous(guide = "none") +
#'   coord_circular(fit = "labels") +
#'   theme_ggchord_minimal() +
#'   theme(legend.position = "bottom", legend.key.size = grid::unit(7, "mm"),
#'     plot.margin = margin(9, 12, 9, 12)) +
#'   labs(title = "Site shapes anchor at recorded positions")
#' site_comparison
geom_site <- function(mapping = NULL, data = NULL, stat = "identity", position = ggplot2::waiver(),
    ..., location_type = NULL, coord_space = "auto",
    shape = "tick", size = 2, side = "auto", gap = 0, pair_member = NULL, na.rm = FALSE,
    show.legend = NA, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  layer <- ggchord_annotation_layer(mapping, data, "site", shape, !missing(shape), size,
    stat, position, list(...), na.rm, show.legend, inherit.aes, id,
    fixed_size = !missing(size))
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$space <- ggchord_match_choice(coord_space, c("auto", "source", "column"), "coord_space")
  if (!is.null(pair_member))
    pair_member <- ggchord_match_choice(pair_member, c("first", "second", "both"), "pair_member")
  layer$ggchord_params$pair_member <- pair_member
  layer$ggchord_params$side <- ggchord_match_choice(side, c("auto", "positive", "negative", "both"), "side")
  gap <- ggchord_physical_mm(gap, "gap")
  if (length(gap) != 1L) ggchord_stop("gap must be one physical distance")
  layer$ggchord_params$gap <- gap
  layer
}

#' Draw the known members of cleavage events
#'
#' @inheritParams geom_site
#' @param anchor Select the first and second locations on an interval.
#'   Use start, center or end. True boundaries do not use this option.
#' @param unknown_cut Report missing contacts or stop with `"error"`.
#' @return A layer of event markers.
#' @export
#' @examples
#' refs <- data.frame(chr = "A", n = 8)
#' events <- data.frame(chr = "A", upper = c(0, 8), lower = c(3, 6))
#' ggchord() +
#'   geom_seq(aes(seq_id = chr, length = n), data = refs) +
#'   geom_cuts(aes(seq_id = chr, boundary = upper, boundary2 = lower), data = events) +
#'   coord_collinear()
geom_cuts <- function(mapping = NULL, data = NULL, stat = "identity",
    position = ggplot2::waiver(), ..., location_type = NULL, coord_space = "auto",
    anchor = c("start", "end"), side = "auto", shape = "tick", size = 2, gap = 0,
    pair_member = NULL, unknown_cut = "site", na.rm = FALSE, show.legend = NA,
    inherit.aes = TRUE, id = auto_id()) {
  ggchord_check_argument_names(sys.call(), sys.function())
  mapping <- ggchord_local_mapping(mapping, ggchord_slots$geom_cuts, "geom_cuts()")
  layer <- ggchord_annotation_layer(mapping, data, "cut", shape, !missing(shape), size,
    stat, position, list(...), na.rm, show.legend, inherit.aes, id, fixed_size = !missing(size),
    extra_roles = c("start", "end", "boundary2"))
  layer$ggchord_params$event <- TRUE
  layer$ggchord_params$cut_anchor <- anchor
  layer$ggchord_params$anchor_explicit <- !missing(anchor)
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$space <- ggchord_match_choice(coord_space, c("auto", "source", "column"), "coord_space")
  if (!is.null(pair_member))
    pair_member <- ggchord_match_choice(pair_member, c("first", "second", "both"), "pair_member")
  layer$ggchord_params$pair_member <- pair_member
  layer$ggchord_params$side <- ggchord_match_choice(side, c("auto", "positive", "negative", "both"), "side")
  gap <- ggchord_physical_mm(gap, "gap")
  if (length(gap) != 1L) ggchord_stop("gap must be one physical distance")
  layer$ggchord_params$gap <- gap
  layer$ggchord_params$unknown_cut <- ggchord_match_choice(unknown_cut, c("site", "error"), "unknown_cut")
  layer
}

#' Label source point annotations
#' @export
#' @param mapping Aesthetic mapping from `aes()`. A local mapping overrides the matching inherited channel.
#' @param data Optional label table or function. With a bound anchor, the default data consists of the target entities.
#' @param stat A compatible ggplot2 Stat or its name. The default uses the supplied records.
#' @param anchor Use auto or center to follow the resolved point.
#' @param location_type Address convention for an independent label.
#' @param pair_member Select the first or second member of a pair.
#' @param layer Use [auto_layer()] to follow the unique compatible layer, a layer ID to select a target, or `NULL` for independent labels.
#' @param position Position adjustment. For bound labels, leave this unset to follow the target layer.
#' @param label_layout A fixed or repelled label layout declaration.
#' @param leader How to route the optional label leader: `"auto"`, `"none"`,
#'   `"straight"` or `"elbow"`. Set fixed `segment_colour`, `segment_linewidth`,
#'   `segment_linetype` or `segment_alpha` through `...`.
#' @param outside_size Optional initial size for outside labels, in millimetres.
#' @param ... Additional named visual styles and parameters accepted by this layer.
#' @param na.rm Suppress warnings for missing observations that the layer can omit.
#' @param show.legend Logical or named logical indicating whether the layer contributes legend keys.
#' @param inherit.aes Whether to inherit plot mappings and evaluate them on the layer data.
#' @param id Layer identifier. [auto_id()] assigns a plot-local ID. Use a name for explicit references.
#' @return A ggplot2 layer for addition to a plot.
#' @details On a discrete reference, an ordinary site label points to the
#' centre of residue `pos` (numbered from one). On a continuous reference,
#' `pos` is the actual coordinate from zero through the reference length.
#' The position export marks continuous anchors with
#' `source_anchor$coordinate_type = "continuous"`.
#' For a cut, supply `seq_id`, the label, and
#' `cut_top` or `cut_bottom`. Both fields number the boundaries between
#' residues from zero through the sequence length. A label uses `cut_top`
#' when available and otherwise uses `cut_bottom`. The same rule applies
#' to an independent label and to a label bound to a cut layer.
#' An additional `pos` can record the recognition site. Display windows
#' select independent cut labels by their cleavage boundary, including
#' both ends of the window. The position export preserves the source
#' boundary and marks it with `source_anchor$coordinate_type = "interbase"`.
#' For an independent cut label outside a closed circular backbone, an
#' automatic leader starts at its painted outer edge on the boundary's ray.
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' one_seq <- seqs[1, , drop = FALSE]
#'
#' sites <- data.frame(seq_id = "A", pos = 300, site_id = "s1", label = "Variant 300")
#'
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_site(aes(seq_id = seq_id, pos = pos), data = sites, id = "sites") +
#'   geom_site_label(aes(label = label), layer = "sites") +
#'   coord_circular()
#'
#' standalone <- data.frame(seq_id = "A", pos = 300L, label = "Site at 300")
#' ggchord(one_seq, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_site_label(aes(seq_id = seq_id, pos = pos, label = label), data = standalone, layer = NULL) +
#'   coord_circular()
geom_site_label <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, layer = auto_layer(), pair_member = NULL, anchor = "auto",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  ggchord_match_arg(anchor, c("auto", "center"))
  layer <- ggchord_domain_label(mapping, data, stat, layer, "site", position,
    label_layout, leader, "site", list(...), na.rm, show.legend, inherit.aes, id,
    outside_size = outside_size)
  layer$ggchord_params$anchor_role <- "site"
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- pair_member
  layer
}

#' Label cleavage events
#'
#' @inheritParams geom_site_label
#' @param anchor Select the first known member with auto, or start, center or
#'   end of a recognition interval.
#' @return A label layer with one default request per visible cleavage event.
#'   Automatic requests omit events with no known member.
#' @examples
#' refs <- data.frame(chr = "A", n = 100)
#' events <- data.frame(chr = "A", a = 25, b = 29, enzyme = "E")
#' ggchord() +
#'   geom_seq(aes(seq_id = chr, length = n), data = refs) +
#'   geom_cuts(aes(seq_id = chr, boundary = a, boundary2 = b), data = events, id = "cuts") +
#'   geom_cuts_label(aes(label = enzyme), layer = "cuts") +
#'   coord_collinear()
#' @export
geom_cuts_label <- function(mapping = NULL, data = NULL, stat = "identity", position = NULL,
    ..., location_type = NULL, layer = auto_layer(), pair_member = NULL, anchor = "auto",
    label_layout = ggplot2::waiver(), leader = "auto", outside_size = NULL, na.rm = FALSE,
    show.legend = FALSE, inherit.aes = TRUE, id = auto_id()) {

  ggchord_check_argument_names(sys.call(), sys.function())
  anchor <- ggchord_match_arg(anchor, c("auto", "start", "center", "end"))
  if (!is.null(pair_member))
    pair_member <- ggchord_match_choice(pair_member, c("first", "second"), "pair_member")
  layer <- ggchord_domain_label(mapping, data, stat, layer, "site", position,
    label_layout, leader, "site", list(...), na.rm, show.legend, inherit.aes, id,
    outside_size = outside_size)
  layer$ggchord_params$anchor_role <- "cuts"
  layer$ggchord_params$event_anchor <- anchor
  layer$ggchord_params$location_type <- location_type
  layer$ggchord_params$pair_member <- pair_member
  layer
}

ggchord_site_empty <- function() data.frame(
  x = numeric(), y = numeric(), group = integer(), seq_id = character(),
  source_row = integer(), .component = character(), normal_offset = numeric(),
  .shape_spec = character(), .shape_part = character(), .block_size = numeric(), cut_side = character()
)

ggchord_identity_sizes <- function(value, n) {
  if (!is.numeric(value) || any(is.nan(value) | is.infinite(value) | value < 0, na.rm = TRUE))
    ggchord_stop("I(size) requires finite, non-negative sizes in millimetres or NA")
  rep_len(as.numeric(value), n)
}

# Site and label dimensions enter geometry before ggplot2 draws the marks. Train
# each participating size domain once across its layers, before faceting.
ggchord_prepare_site_size_scales <- function(plot, grid_labels = NULL) {
  layers <- plot$layers
  mapping <- lapply(layers, function(layer) {
    if (!is.null(layer$aes_params$size)) return(NULL)
    if (!is.null(layer$ggchord_type))
      return(ggchord_start_mapping(layer$ggchord_input_mapping$size %||%
        if (!is.null(grid_labels) && isTRUE(layer$inherit.aes)) plot$mapping$size))
    if (!"size" %in% layer$geom$aesthetics()) return(NULL)
    ggchord_start_mapping(layer$mapping$size %||% if (isTRUE(layer$inherit.aes)) plot$mapping$size)
  })
  physical <- which(vapply(layers, function(layer) {
    p <- layer$ggchord_params
    (identical(layer$ggchord_type, "restriction_site") && !isTRUE(p$fixed_size)) ||
      (identical(layer$ggchord_type, "domain_label") && !isTRUE(p$label_size_fixed))
  }, logical(1)) & lengths(mapping) > 0L)
  if (!length(physical)) return(plot)
  previous_plot <- last_plot()
  on.exit(set_last_plot(previous_plot), add = TRUE)

  scopes <- Filter(function(scope) "size" %in% scope$aesthetics, ggchord_scale_scopes(plot))
  mapped <- which(lengths(mapping) > 0L)
  global <- setdiff(mapped, unlist(lapply(scopes, `[[`, "selected")))
  domains <- c(scopes, list(list(selected = global, scale = plot$scales$get_scales("size"))))
  for (domain in domains) {
    owners <- intersect(physical, domain$selected)
    if (!length(owners)) next
    selected <- domain$selected[lengths(mapping[domain$selected]) > 0L]
    values <- lapply(selected, function(i) {
      layer <- layers[[i]]
      prepared <- grid_labels[[layer$ggchord_layer_id %||% ""]]
      data <- if (!is.null(prepared)) prepared$input else if (is.null(layer$ggchord_type))
        layer$layer_data(plot$data) else
        ggchord_resolve_layer_input(layer, if (!is.null(grid_labels) &&
          !ggchord_reference_layer(layer$ggchord_params$type %||% "", layer$ggchord_params$label_kind))
          plot$ggchord_alignment else ggchord_layer_fallback(layer, plot$ggchord$data))
      if (!NROW(data)) return(NULL)
      visual <- layer$ggchord_grid_visual_source %||% layer$ggchord_params$visual_source
      cached <- ggchord_visual_value(visual, "size",
        mapping[[i]], data, seq_len(nrow(data)))
      if (!is.null(cached)) return(cached[[1L]])
      ggchord_eval_input_mapping("size", mapping[[i]], data, ggchord_layer_input_context(layer))
    })
    for (i in owners) {
      id <- layers[[i]]$ggchord_layer_id %||% ""
      if (!is.null(grid_labels[[id]])) {
        layer <- plot$layers[[i]]
        copy <- reconstruct_layer(layer, layer$data, layer$mapping)
        copy$ggchord_params$size_source_values <- values[[match(i, selected)]]
        plot$layers[[i]] <- copy
      }
    }
    values <- Filter(function(x) length(x) && !inherits(x, "AsIs"), values)
    if (!length(values)) next
    # Use ggplot2's active theme and default palette, which can be deferred
    # until its scale is initialized.
    carrier <- ggplot(mapping = aes(x = 0, y = 0, size = value)) + plot$theme
    for (value in values) carrier <- carrier + ggplot2::geom_point(data = data.frame(value = unique(value)))
    if (!is.null(domain$scale)) {
      scale <- domain$scale$clone()
      scale$aesthetics <- "size"
      carrier <- carrier + scale
    }
    trained <- ggplot_build(carrier)$plot$scales$get_scales("size")
    for (i in owners) plot$layers[[i]]$ggchord_params$size_scale <- trained
  }
  plot
}

ggchord_place_mark <- function(marks, direction, gap) {
  inset <- if (length(marks) == 1L && marks[[1L]]$component %in% c("point", "diamond", "block"))
    marks[[1L]]$width / 2 else 0
  tick <- length(marks) == 1L && marks[[1L]]$component == "path"
  lapply(marks, function(mark) {
    distance <- if (tick) mark$normal - min(mark$normal) else abs(mark$normal)
    mark$normal <- direction * (distance + inset + gap)
    mark
  })
}

ggchord_site_geometry <- function(layer, input, layout, plot) {
  if (!NROW(input)) return(ggchord_site_empty())
  ggchord_require_columns(input, "seq_id", "geom_site()")
  p <- layer$ggchord_params
  visual <- layer$ggchord_input_mapping
  ids <- as.character(input$seq_id)
  lens <- unname(layout$sequence_reference$lens[ids])
  is_cont <- ggchord_is_continuous_unit(layout$seq_unit %||% layout$sequence_reference$seq_unit)
  residue <- input$.site_edge %||% ggchord_residue_center(input$pos, continuous = is_cont)
  if (anyNA(lens) || length(residue) != nrow(input) ||
      any(!is.na(residue) & (!is.finite(residue) | residue < 0 | residue > lens)))
    ggchord_stop("geom_site(): invalid point on the source reference")
  position <- p$feature_position
  strategy <- position$strategy %||% "identity"
  at_cut <- identical(p$annotation_location, "cut")
  caller <- paste0("Site layer '", layer$ggchord_layer_id %||% p$id, "'")
  if (at_cut && strategy != "identity")
    ggchord_stop(caller, ": cuts require identity Position to preserve their exact contacts")
  ggchord_validate_position_controls(input, switch(strategy,
    feature_offset = "position_offset", site_spread = "position_priority", character()), caller)
  offsets <- ggchord_position_values(position, "offset", input, layout)
  if (strategy == "feature_offset" && !is.null(input$position_offset))
    offsets <- ifelse(is.na(input$position_offset), offsets, input$position_offset)
  shape <- rep(p$site_shape, nrow(input))
  size <- rep(p$site_size, nrow(input))
  for (channel in c("shape", "size")) {
    if (isTRUE(p[[paste0("fixed_", channel)]])) next
    start <- ggchord_start_mapping(visual[[channel]])
    if (is.null(start)) next
    cached <- ggchord_visual_value(p$visual_source, channel, start, input, seq_len(nrow(input)))
    mapped <- if (is.null(cached)) ggchord_eval_input_mapping(channel, start, input, "geom_site()") else cached[[1L]]
    if (!length(mapped) %in% c(1L, nrow(input)))
      ggchord_stop("geom_site(): invalid length for ", channel, " mapping")
    if (channel == "size" && inherits(mapped, "AsIs")) {
      size <- ggchord_identity_sizes(mapped, nrow(input))
      next
    }
    if (channel == "shape") {
      scale <- p$shape_scale %||% plot$scales$get_scales("shape")
      if (is.null(scale)) ggchord_stop("geom_site(): shape mapping requires an explicit visual scale")
      scale <- scale$clone()
      transformed <- scale$transform(mapped)
      scale$train(transformed)
    } else {
      scale <- p$size_scale
      if (is.null(scale)) next
      transformed <- scale$transform(mapped)
    }
    mapped <- rep_len(scale$map(transformed), nrow(input))
    if (channel == "shape") shape <- as.character(mapped) else size <- mapped
  }
  allowed <- ggchord_site_location_shapes(p$annotation_location)
  values <- unique(shape)
  specs <- lapply(values, ggchord_parse_feature_shape)
  by_row <- specs[match(shape, values)]
  shape_values <- shape
  shape <- vapply(by_row, `[[`, character(1), "name")
  if (anyNA(shape) || any(!shape %in% allowed))
    ggchord_stop("geom_site(): shape scale must produce ", paste(allowed, collapse = ", "))
  if (any(!shape %in% ggchord_site_filled_shapes) &&
      "fill" %in% c(names(layer$aes_params), names(visual)))
    ggchord_stop("geom_site(): fill applies to point, diamond, block and lollipop symbols")
  if (p$explicit_cut && (!at_cut || any(!shape %in% c("tick", "cut"))))
    ggchord_stop("geom_site(): unknown_cut requires a cut location with shape 'tick' or 'cut'")
  if ((at_cut || any(shape == "cut")) && identical(layout$seq_unit, "aa"))
    ggchord_stop("geom_site(): cleavage boundaries require bp coordinates")
  boundary <- lapply(c("cut_top", "cut_bottom"), function(column) {
    if (isTRUE(p$event)) return(rep(NA_real_, nrow(input)))
    values <- input[[column]] %||% rep(NA_real_, nrow(input))
    if (!ggchord_interbase_numeric(values) ||
        any(ggchord_invalid_interbase(values) | (!is.na(values) & values > lens)))
      ggchord_stop("geom_site(): cut positions must be interbase boundaries in 0..length")
    values
  })
  source_top <- input$.window_source_cut_top %||% boundary[[1L]]
  source_bottom <- input$.window_source_cut_bottom %||% boundary[[2L]]
  marks <- vector("list", nrow(input))
  has_pair_col <- "pair_member" %in% names(visual) ||
    (isTRUE(p$instance_input) && !is.null(input$pair_member))
  for (row in seq_len(nrow(input))) {
    profile <- by_row[[row]]
    width <- size[row]
    if (profile$name %in% c("block", "tick", "cut")) width <- profile$body_width %||% width
    if (profile$name %in% c("circle", "diamond")) width <- profile$head_width %||% width
    if (is.na(width)) next
    cut <- c(boundary[[1L]][row], boundary[[2L]][row])
    paths <- layout$pair_paths[[ids[row]]]
    # A crop can hide a documented boundary. Keep the single mark attached
    # to the chosen source strand, and reserve fallback for unknown cuts.
    if (isTRUE(p$event)) {
      if (!is.null(p$pair_member) && p$pair_member %in% c("first", "second") &&
          p$side %in% c("positive", "negative")) {
        natural <- if (!is.null(paths)) paths$side[[p$pair_member]] else
          if (p$pair_member == "first") 1 else -1
        requested <- if (p$side == "positive") 1 else -1
        if (requested != natural) ggchord_stop("pair_member conflicts with the selected side")
      }
      edge <- c(first = input$.member_first[row], second = input$.member_second[row])
      known <- names(edge)[!is.na(edge)]
      if (length(p$pair_member) && p$pair_member %in% c("first", "second")) known <- intersect(known, p$pair_member)
      if (!length(known)) {
        src_first <- (input$.window_source_.member_first %||% input$.member_first)[row]
        src_second <- (input$.window_source_.member_second %||% input$.member_second)[row]
        fb <- if (!is.null(input$.cut_fallback_pos)) input$.cut_fallback_pos[row] else NA_real_
        if (is.na(src_first) && is.na(src_second) && !is.na(fb) &&
            identical(p$unknown_cut, "site") && profile$name %in% c("tick", "cut")) {
          glyph <- ggchord_anchor_mark(profile, "site", fb, c(NA_real_, NA_real_), width)
          marks[[row]] <- glyph
        }
        next
      }
      marks[[row]] <- unlist(lapply(known, function(member) {
        contact <- edge[[member]]
        pair <- rep(NA_real_, 2L)
        pair[match(member, c("first", "second"))] <- contact
        natural <- if (!is.null(paths)) paths$side[[member]] else if (member == "first") 1 else -1
        direction <- switch(p$side, positive = 1, negative = -1, natural)
        inset <- abs(paths$extent[[member]] %||% 0)
        glyph <- ggchord_anchor_mark(profile, "cut", contact, pair, width)
        ggchord_place_mark(glyph, direction, p$gap + inset)
      }), recursive = FALSE)
      next
    }
    if (is.na(residue[row])) next
    if (at_cut) {
      source_side <- match(TRUE, !is.na(c(source_top[row], source_bottom[row])))
      if (!is.na(source_side) && (all(is.na(cut)) ||
          (profile$name == "tick" && is.na(cut[source_side])))) next
    }
    if (at_cut && p$unknown_cut == "error" && all(is.na(cut)))
      ggchord_stop("geom_site(): no documented cut for source row ", row)
    if (!at_cut) {
      if (is.null(paths)) {
        if (!is.null(p$pair_member) || (has_pair_col && !is.na(input$pair_member[row])))
          ggchord_stop("geom_site(): pair_member requires layout_pair() on reference '", ids[row], "'")
      } else {
        row_member <- if (has_pair_col) as.character(input$pair_member[row]) else NULL
        if (!is.null(row_member)) {
          if (is.na(row_member) || !row_member %in% c("first", "second"))
            ggchord_stop("geom_site(): pair_member must be 'first' or 'second'")
          members <- if (!is.null(p$pair_member) && p$pair_member != "both" && row_member != p$pair_member)
            character() else row_member
        } else {
          if (is.null(p$pair_member))
            ggchord_stop("geom_site(): paired reference '", ids[row],
              "' requires explicit pair_member ('first', 'second', or 'both') or aes(pair_member = ...)")
          members <- if (p$pair_member == "both") names(paths$offset) else p$pair_member
        }
        if (!length(members)) next
        glyph <- ggchord_anchor_mark(profile, p$annotation_location, residue[row], cut, width)
        marks[[row]] <- unlist(lapply(members, function(member) {
          side_sign <- paths$side[[member]]
          if (!identical(p$side %||% "auto", "auto") && p$side %in% c("positive", "negative"))
            side_sign <- if (p$side == "positive") 1 else -1
          if (isTRUE(p$gap > 0) || !identical(p$side %||% "auto", "auto") ||
              profile$name %in% c("arrow", "lollipop")) {
            ggchord_place_mark(glyph, side_sign, p$gap + abs(paths$extent[[member]]))
          } else {
            lapply(glyph, function(m) {
              m$normal <- m$normal + paths$offset[[member]]
              m
            })
          }
        }), recursive = FALSE)
        next
      }
    }
    glyph <- ggchord_anchor_mark(profile, p$annotation_location, residue[row], cut, width)
    marks[[row]] <- if (!at_cut && (!identical(p$side %||% "auto", "auto") || isTRUE(p$gap > 0))) {
      directions <- switch(p$side, both = c(1, -1), negative = -1, 1)
      unlist(lapply(directions, function(sign) ggchord_place_mark(glyph, sign, p$gap)), recursive = FALSE)
    } else glyph
  }
  feature_rows <- rep(seq_along(marks), lengths(marks))
  if (!length(feature_rows)) return(ggchord_site_empty())
  marks <- unlist(marks, recursive = FALSE, use.names = FALSE)
  normals <- lapply(marks, `[[`, "normal")
  along <- unlist(lapply(marks, function(mark) mark$along %||% numeric(length(mark$normal))),
    use.names = FALSE)
  group <- rep(seq_along(marks), lengths(normals))
  source <- feature_rows[group]
  mark_pos <- vapply(marks, `[[`, numeric(1), "pos")[group]
  mark_offset <- offsets[source] + unlist(normals, use.names = FALSE)

  # The same reference frame serves all contacts, displaced symbols and
  # vertices. Batch them so a circular path is interpolated once per reference.
  contact <- residue
  if (isTRUE(p$event) && !is.null(input$.cut_fallback_pos)) {
    fb_rows <- is.na(contact) & !is.na(input$.cut_fallback_pos)
    contact[fb_rows] <- input$.cut_fallback_pos[fb_rows]
  }
  if (at_cut) {
    bottom <- !is.na(boundary[[2L]])
    top <- !is.na(boundary[[1L]])
    contact[bottom] <- boundary[[2L]][bottom]
    contact[top] <- boundary[[1L]][top]
  }
  drawn <- unique(feature_rows)
  reference <- c(ids[drawn], ids[drawn], ids[source])
  pos <- c(contact[drawn], contact[drawn], mark_pos)
  offset <- c(rep(0, length(drawn)), offsets[drawn], mark_offset)
  projected <- matrix(NA_real_, nrow = length(pos), ncol = 2L)
  for (rows in split(seq_along(reference), reference)) {
    projected[rows, ] <- ggchord_track_point(pos[rows], reference[rows[1L]], 0, offset[rows], layout)
  }
  anchor <- match(source, drawn)
  symbol <- length(drawn) + anchor
  vertex <- 2L * length(drawn) + seq_along(source)
  tips <- which(along != 0)
  for (rows in split(tips, ids[source[tips]])) {
    id <- ids[source[rows[1L]]]
    normal <- ggchord_track_frame(mark_pos[rows], id, layout)$normal
    tangent <- cbind(normal[, 2L], -normal[, 1L])
    metric <- ggchord_track_units(ggchord_track_metric_vector(tangent, id, layout), layout)
    projected[vertex[rows], ] <- projected[vertex[rows], , drop = FALSE] +
      tangent * (along[rows] * metric)
  }
  contacts <- projected[anchor, , drop = FALSE]
  if (isTRUE(p$event)) {
    for (rows in split(seq_along(source), ids[source]))
      contacts[rows, ] <- ggchord_track_point(mark_pos[rows], ids[source[rows[1L]]], 0, 0, layout)
  }
  data.frame(x = projected[vertex, 1L], y = projected[vertex, 2L],
    group = group, seq_id = ids[source], source_row = source,
    .component = vapply(marks, `[[`, character(1), "component")[group],
    normal_offset = offsets[source] * ggchord_units_per_mm(),
    anchor_x = contacts[, 1L], anchor_y = contacts[, 2L],
    x0 = projected[symbol, 1L], y0 = projected[symbol, 2L],
    .position_offset_mm = offsets[source], .shape_spec = shape_values[source],
    .shape_part = vapply(marks, `[[`, character(1), "part")[group],
    .block_size = vapply(marks, `[[`, numeric(1), "width")[group],
    cut_side = vapply(marks, `[[`, character(1), "side")[group], row.names = NULL)
}
