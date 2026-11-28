# Logical annotation requests keep source identity, physical footprints and
# draw geometry together throughout region selection.
ggchord_resolve_label_policy <- function(declared, scenario, kind, role, region, center) {
  if (!inherits(declared, "waiver")) return(list(layout = declared, origin = "explicit"))
  if (isTRUE(center)) return(list(layout = layout_label_fixed(
    orientation = "horizontal", offset = 0), origin = "geom"))
  if (kind == "sequence") return(list(layout = layout_label_fixed(
    orientation = "horizontal", offset = 3), origin = "geom"))
  if (scenario == "plasmid") {
    if (kind == "site" || identical(role, "primer"))
      return(list(layout = layout_label_repel(region = "outside"), origin = "scenario"))
    if (region %in% c("inside", "outside", "backbone")) {
      fallback <- if (region == "inside") c("inside", "outside") else "outside"
      return(list(layout = layout_label_repel(region = "on_feature", fallback = fallback),
        origin = "scenario+anchor_region"))
    }
  }
  list(layout = layout_label_repel(region = "adjacent"), origin = "geom")
}

ggchord_label_styles <- function(layer, input, plot) {
  p <- layer$ggchord_params
  n <- nrow(input)
  visual <- layer$ggchord_input_mapping
  if (isTRUE(layer$inherit.aes))
    for (field in setdiff(names(plot$mapping), names(visual))) visual[[field]] <- plot$mapping[[field]]
  evaluate <- function(field, default) {
    if (is.null(visual[[field]])) return(rep_len(default, n))
    mapping <- ggchord_start_mapping(visual[[field]])
    value <- if (field %in% layer$ggchord_role_aes && field %in% names(input)) input[[field]] else
      if (!is.null(mapping)) ggchord_eval_input_mapping(field, mapping, input, "Label style")
    rep_len(value %||% default, n)
  }
  styles <- list(size = rep_len(p$label_size, n))
  defaults <- list(angle = NA_real_, hjust = NA_real_, vjust = NA_real_, family = "",
    fontface = "plain", lineheight = 1.2)
  for (field in names(defaults)) styles[[field]] <- if (is.null(p$text_style[[field]]))
    evaluate(field, defaults[[field]]) else rep_len(p$text_style[[field]], n)
  if (!isTRUE(p$label_size_fixed) && !is.null(visual$size)) {
    if (!is.null(p$outer_size)) ggchord_stop("outer_size conflicts with mapped size")
    values <- evaluate("size", p$label_size)
    size_scale <- p$size_scale %||% plot$scales$get_scales("size")
    if (is.null(size_scale)) size_scale <- if (is.factor(values) || is.character(values))
      ggplot2::scale_size_discrete() else ggplot2::scale_size_continuous()
    if (is.null(p$size_scale)) {
      size_scale <- size_scale$clone()
      size_scale$train(size_scale$transform(values))
    }
    styles$size <- size_scale$map(size_scale$transform(values))
    styles$size[!is.finite(styles$size)] <- p$label_size
  }
  styles$has_fill <- rep(!is.null(visual$fill) ||
    (!is.null(layer$aes_params$fill) && any(!is.na(layer$aes_params$fill))), n)
  styles$has_fill[is.na(styles$has_fill)] <- FALSE
  for (field in c("hjust", "vjust")) {
    if (is.character(styles[[field]])) {
      positions <- if (field == "hjust") c(left = 0, center = .5, right = 1) else
        c(bottom = 0, center = .5, middle = .5, top = 1)
      home <- styles[[field]]
      styles[[field]] <- unname(positions[home])
      bad <- !is.na(home) & is.na(styles[[field]])
      if (any(bad)) ggchord_stop("Label candidate ", field,
        " must be numeric or one of ", paste(names(positions), collapse = ", "))
    }
  }
  styles
}

ggchord_label_center_resources <- function(plot, layout) {
  policy <- ggchord_annotation_policy(plot)
  metric <- ggchord_annotation_metric(layout) * 25.4
  padding <- policy$center_padding / 25.4
  layers <- Filter(function(layer) identical(layer$ggchord_type, "domain_label") &&
    identical(layer$ggchord_params$anchor, "center"), plot$layers)
  boxes <- lapply(layers, function(layer) {
    input <- ggchord_resolve_layer_input(layer, plot$ggchord$data$seq_data)
    if (!NROW(input)) return(NULL)
    p <- layer$ggchord_params
    styles <- ggchord_label_styles(layer, input, plot)
    text <- as.character(input$label %||% input$source_accver %||% input$accver)
    strategy <- ggchord_resolve_label_policy(p$label_layout, policy$scenario,
      "sequence", NULL, NA_character_, TRUE)$layout
    if (strategy$fit == "wrap") text <- ggchord_label_wrap_text(text, strategy$wrap)
    hjust <- ifelse(is.finite(styles$hjust), styles$hjust, .5)
    vjust <- ifelse(is.finite(styles$vjust), styles$vjust, .5)
    angle <- ifelse(is.finite(styles$angle), styles$angle,
      if (strategy$orientation %in% c("vertical", "normal")) 90 else 0)
    row <- data.frame(text = text, size = styles$size, family = styles$family,
      fontface = styles$fontface, lineheight = styles$lineheight,
      hjust = hjust, vjust = vjust, text_angle = angle,
      text_x = rep_len(strategy$along, nrow(input)) / 25.4,
      text_y = rep_len(strategy$offset, nrow(input)) *
        (if (strategy$side == "negative") -1 else 1) / 25.4)
    ggchord_text_boxes(row, units_per_inch = 1, box_padding = padding)
  })
  boxes <- ggchord_rbind_fill(boxes) %||% ggchord_text_boxes(data.frame())
  radius <- if (nrow(boxes)) max(sqrt(rowSums(ggchord_boxes_corners(boxes)^2))) * 25.4 else 0
  circle <- if (is.null(policy$center_radius)) 0 else policy$center_radius + policy$center_padding
  list(radius_mm = max(radius, circle), circle_mm = circle, boxes = boxes, metric = metric)
}

ggchord_label_requests <- function(layer, input, plot, layout, target, target_geometry) {
  if (!NROW(input)) return(list())
  p <- layer$ggchord_params
  kind <- ggchord_label_kind(p, input)
  owner <- p$anchor_layer
  if (!is.null(owner) && !NROW(target)) ggchord_stop(
    "Label layer '", layer$ggchord_layer_id, "': anchor '", owner, "' is absent from this panel")
  anchor <- p$anchor
  if (anchor == "auto") anchor <- if (identical(p$anchor_role, "primer")) "head" else "middle"
  if (kind == "site" && !anchor %in% c("site", "middle"))
    ggchord_stop("A Site or Cut label anchors to its residue position. Use anchor = 'auto'.")
  center <- anchor == "center"
  if (center && !isTRUE(layout$circular)) ggchord_stop("A centre label requires coord_circular()")
  ids <- as.character(input$accver)
  if (any(!ids %in% layout$seqs)) ggchord_stop("Label data contains an unknown reference")
  lens <- unname(layout$sequence_reference$lens[ids])
  matched <- seq_len(nrow(input))
  rows <- matched
  identity <- NULL
  entity_rows <- NULL
  source <- input
  if (!is.null(target)) {
    matched <- ggchord_label_match(input, target, kind, isTRUE(p$anchor_same_source), p$anchor_location)
    entity_rows <- attr(matched, "entity_rows")
    identity <- attr(matched, "annotation_identity")
    if (isTRUE(p$anchor_default_data)) rows <- rows[!duplicated(matched)]
    source <- target[matched, , drop = FALSE]
  }
  if (kind == "sequence") {
    pos <- switch(anchor, start = rep(0, nrow(input)), end = lens, lens / 2)
  } else if (kind == "site") {
    ggchord_require_columns(source, c("accver", "pos"), "Site label")
    pos <- source$pos
  } else {
    ggchord_require_columns(source, c("accver", "start", "end"), "Feature label")
    strand <- source$.feature_biological_strand %||% source$strand %||% rep(".", nrow(source))
    if (anchor %in% c("head", "tail") && any(!strand %in% c("+", "-")))
      ggchord_stop("head and tail anchors require a known biological strand")
    if (!is.null(entity_rows)) {
      if (is.null(source$segments)) source$segments <- rep(list(NULL), nrow(source))
      for (i in rows[lengths(entity_rows)[rows] > 1L]) {
        parts <- lapply(entity_rows[[i]], function(row) {
          runs <- target$segments[[row]]
          if (NROW(runs)) runs else target[row, c("start", "end"), drop = FALSE]
        })
        source$segments[[i]] <- ggchord_rbind_fill(parts)
      }
    }
    pos <- ggchord_feature_label_position(source, lens, anchor, strand)
    if (!is.null(entity_rows)) for (i in rows[lengths(entity_rows)[rows] > 1L]) {
      members <- entity_rows[[i]]
      covers <- members[target$start[members] <= pos[i] & target$end[members] >= pos[i]]
      if (length(covers)) matched[i] <- covers[1L]
    }
  }
  minimum <- if (kind == "sequence") 0 else 1
  if (!is.numeric(pos) || any(!is.finite(pos) | pos < minimum | pos > lens) ||
      (kind == "site" && any(pos != trunc(pos))))
    ggchord_stop("Label anchor positions are outside their reference")
  if (kind != "sequence" && is.null(input$label))
    ggchord_stop("Provide a label column or map aes(label = ...)")
  label <- as.character(input$label %||% input$source_accver %||% input$accver)
  rows <- rows[!is.na(label[rows]) & nzchar(label[rows])]
  scenario <- ggchord_annotation_policy(plot)$scenario
  metrics <- ggchord_annotation_metric(layout) * 25.4
  styles <- ggchord_label_styles(layer, input, plot)
  priority <- input$position_priority %||% rep(0, nrow(input))
  if (!is.numeric(priority) || any(!is.finite(priority)))
    ggchord_stop("Label position_priority must contain finite numbers")
  body <- match(matched, target_geometry$source_row)
  normal_offset <- rep(0, nrow(input))
  position <- p$feature_position
  if (is.null(target) && ggchord_local_position(position))
    normal_offset <- ggchord_position_values(position, "offset", input, layout)
  identifier <- layer$ggchord_layer_id
  input_ids <- input$entity_id %||% input$feature_id %||% input$site_id %||%
    input$primer_id %||% rep(NA_character_, nrow(input))
  if (is.null(identity) && kind != "sequence") {
    location <- if (kind == "feature") "interval" else
      ggchord_annotation_location(input, caller = "Label data")
    identity <- ggchord_annotation_identity(input, location, caller = "Label data")
  }
  lapply(rows, function(i) {
    id <- ids[i]
    frame <- ggchord_panel_backbone_frame(layout, id, pos[i])
    xy <- drop(frame$xy) / metrics
    normal <- drop(frame$normal) / metrics
    normal <- normal / sqrt(sum(normal^2))
    tangent <- c(normal[2L], -normal[1L])
    geometry_offset <- target_geometry$normal_offset[body[i]]
    if (kind == "site") geometry_offset <- 0
    offset <- if (length(geometry_offset) && is.finite(geometry_offset)) {
      direction <- drop(frame$normal)
      sqrt(sum((direction / metrics)^2)) * geometry_offset
    } else normal_offset[i] / 25.4
    display <- xy + normal * offset
    if (kind == "site" && !is.null(target_geometry$anchor_x)) {
      real <- c(target_geometry$anchor_x[body[i]], target_geometry$anchor_y[body[i]])
      if (length(real) == 2L && all(is.finite(real))) display <- real / metrics
    }
    if (center) {
      xy <- display <- c(0, 0)
      normal <- c(0, 1)
      tangent <- c(1, 0)
    }
    if (kind == "feature" && anchor %in% c("head", "tail") &&
        !is.null(target_geometry$.feature_tip)) {
      tip <- target_geometry[target_geometry$source_row == matched[i] &
        target_geometry$.feature_tip %in% anchor, c("x", "y"), drop = FALSE]
      if (nrow(tip)) {
        points <- sweep(as.matrix(tip), 2L, metrics, "/")
        display <- points[which.min(rowSums(sweep(points, 2L, display)^2)), ]
      }
    }
    body_region <- target_geometry$.body_region[body[i]] %||%
      target_geometry$body_region[body[i]] %||% NA_character_
    resolved <- ggchord_resolve_label_policy(p$label_layout, scenario, kind, p$anchor_role,
      body_region, center)
    strategy <- resolved$layout
    regions <- if (inherits(strategy, "LabelLayoutRepel"))
      c(strategy$region, strategy$fallback) else "fixed"
    if (!isTRUE(layout$circular) && any(regions %in% c("inside", "outside")))
      ggchord_stop("Label layer '", identifier, "' requires a radial reference for ",
        paste(intersect(regions, c("inside", "outside")), collapse = "/"))
    if (any(regions == "on_feature") && is.null(owner))
      ggchord_stop("Label layer '", identifier, "': on_feature requires a bound feature")
    original <- entity_rows[[i]] %||% matched[i]
    entity <- identity$id[matched[i]] %||% input_ids[i]
    stable <- identity$key[matched[i]] %||% as.character(input_ids[i])
    members <- input$source_members[i]
    if (is.null(members)) {
      members <- if (is.null(target)) list(input$.source_row[i] %||% i) else
        (target$source_members %||% as.list(target$.source_row %||% seq_len(nrow(target))))[original]
    }
    reference <- as.character(source$source_accver[i] %||% source$accver[i])
    source_pos <- source$.window_source_pos[i] %||% pos[i]
    if (!is.null(source$.window_source_start) && kind == "feature") {
      instance <- layout$display_instances
      at <- match(id, instance$key)
      if (length(at) && !is.na(at)) source_pos <- pos[i] + instance$window_start[at] - 1
    }
    if (center) source_pos <- NA_real_
    request_id <- paste(identifier, id, stable, format(pos[i]), label[i], sep = "/")
    row <- data.frame(x = display[1L] * metrics[1L], y = display[2L] * metrics[2L],
      xend = NA_real_, yend = NA_real_, label = label[i], size = styles$size[i],
      angle = styles$angle[i], hjust = styles$hjust[i], vjust = styles$vjust[i],
      family = styles$family[i], fontface = styles$fontface[i],
      lineheight = styles$lineheight[i], source_row = i, accver = id, group = i,
      anchor_x = display[1L] * metrics[1L], anchor_y = display[2L] * metrics[2L],
      anchor_layer = owner %||% NA_character_, anchor_position = pos[i],
      .component = "text", .perimeter_callout = FALSE, .label_over_feature = FALSE,
      .arc_units = NA_real_, enzyme_label = input$enzyme_label[i] %||% NA_character_,
      coordinate_label = input$coordinate_label[i] %||% NA_character_,
      label_order = NA_character_, .leader_crosses_backbone = FALSE,
      .ggchord_composite_label = FALSE, annotation_side = NA_character_,
      .leader_crosses_text = FALSE, .label_renderer = "text", request_id = request_id)
    row$.label_glyphs <- list(NULL)
    row$.label_leaders <- list(NULL)
    record <- data.frame(owner_layer = identifier, entity_id = as.character(entity %||% NA_character_),
      placement_unit_id = as.character(target_geometry$.placement_unit_id[body[i]] %||%
        target_geometry$placement_unit_id[body[i]] %||% NA_character_),
      request_id = request_id, view_path = "", PANEL = 1L, reference_id = reference,
      display_instance = as.character(input$display_instance_id[i] %||% id),
      declared_position = if (is.null(p$declared_label_position)) NA_character_ else
        position$strategy %||% "identity",
      resolved_position = if (!is.null(owner)) "bound" else position$strategy %||% "identity",
      default_origin = resolved$origin, body_region = body_region,
      anchor_owner = owner %||% NA_character_)
    record$source_members <- list(unique(unlist(members, use.names = FALSE)))
    record$source_anchor <- list(list(accver = reference, pos = source_pos,
      anchor = anchor, kind = kind))
    record$display_anchor <- list(list(x = row$x, y = row$y, angle = NA_real_))
    record$resolved_label_layout <- list(strategy)
    record$candidate_regions <- list(regions)
    list(row = row, record = record, xy = xy, display = display, normal = normal,
      tangent = tangent, strategy = strategy, regions = regions, priority = priority[i],
      matched = original, center = center, kind = kind, has_fill = styles$has_fill[i],
      outer_size = p$outer_size, leader = p$leader, anchor = anchor,
      parse = isTRUE(layer$geom_params$parse),
      style_locked = any(is.finite(c(styles$angle[i], styles$hjust[i], styles$vjust[i]))),
      allow_overlap = identical(strategy$overlap, "allow") || identical(strategy$overflow, "overlap"))
  })
}

ggchord_label_hard_resources <- function(plot, layout, metrics) {
  registry <- layout$layer_geometry
  background <- vapply(plot$layers, function(layer)
    identical(layer$ggchord_params$feature_role, "region"), logical(1))
  background_ids <- vapply(plot$layers[background], function(layer)
    layer$ggchord_layer_id, character(1))
  protected_registry <- registry[setdiff(names(registry), background_ids)]
  polygons <- ggchord_annotation_polygons(protected_registry, metrics)
  for (site in layout$site_footprints) {
    site$x <- site$x / metrics[1L]
    site$y <- site$y / metrics[2L]
    polygons[[length(polygons) + 1L]] <- site
  }
  # Track envelopes cover complete bands, including empty numeric values.
  for (band in layout$track_band_polygons) {
    band$x <- band$x / metrics[1L]
    band$y <- band$y / metrics[2L]
    band$source_row <- NA_integer_
    band$.label_polygon_owner <- paste0("track:", band$track_id[1L])
    polygons[[length(polygons) + 1L]] <- band
  }
  backbones <- ggchord_annotation_backbones(layout, metrics)
  for (owner in names(registry)) {
    site <- registry[[owner]]$restriction_site
    if (!NROW(site)) next
    lines <- site[site$.component %in% c("line", "path", "segment", "stem"), , drop = FALSE]
    if (nrow(lines)) {
      pieces <- split(lines, lines$group)
      backbones <- c(backbones, lapply(pieces, function(d)
        data.frame(x0 = head(d$x, -1L) / metrics[1L], y0 = head(d$y, -1L) / metrics[2L],
          x1 = tail(d$x, -1L) / metrics[1L], y1 = tail(d$y, -1L) / metrics[2L])))
    }
    if (length(layout$site_footprints)) next
    points <- site[site$.component %in% c("point", "diamond", "block"), , drop = FALSE]
    if (!nrow(points)) next
    for (i in seq_len(nrow(points))) {
      pt <- points[i, ]
      radius <- (pt$.block_size %||% 1) / (2 * 25.4)
      polygons[[length(polygons) + 1L]] <- data.frame(
        x = pt$x / metrics[1L] + radius * c(-1, 1, 1, -1),
        y = pt$y / metrics[2L] + radius * c(-1, -1, 1, 1),
        source_row = pt$source_row, .label_polygon_owner = owner)
    }
  }
  # The axis engine can still shift or hide an intermediate automatic tick
  # after labels are chosen. Its fixed and terminal text is reserved here.
  boxes <- ggchord_annotation_text_obstacles(registry, layout,
    include_axis = TRUE, scale = metrics, endpoints_only = isTRUE(layout$axis_label_hide_overlaps))
  coord <- plot$coordinates
  limits <- if (identical(coord$fit, "geometry")) ggchord_geometry_limits(layout) else list()
  x <- coord$user_xlim %||% limits$xlim %||% c(-Inf, Inf)
  y <- coord$user_ylim %||% limits$ylim %||% c(-Inf, Inf)
  list(polygons = polygons, polygon_bounds = ggchord_polygon_bounds(polygons),
    polygon_owners = vapply(polygons, function(p) p$.label_polygon_owner[1L], character(1)),
    polygons_source_rows = vapply(polygons, function(p) as.integer(p$source_row[1L]), integer(1)),
    backbones = ggchord_rbind_fill(backbones) %||% data.frame(),
    static_boxes = boxes, xlim = x / metrics[1L], ylim = y / metrics[2L],
    canvas = ggchord_render_dimensions() / 25.4, metrics = metrics)
}

ggchord_label_region_frame <- function(request, layout, metrics) {
  if (!isTRUE(layout$circular)) return(NULL)
  id <- request$row$accver
  at <- match(id, layout$backbone_bounds$accver)
  # Circular projection supplies concentric rails centred on the origin.
  # Region checks use native radii, even under unequal x/y device scales.
  radius <- sqrt(sum((request$xy * metrics)^2))
  inner <- layout$backbone_bounds$inner[at]
  outer <- layout$backbone_bounds$outer[at]
  list(inner = if (length(inner) && is.finite(inner)) inner else radius,
    outer = if (length(outer) && is.finite(outer)) outer else radius)
}

ggchord_label_radial_distance <- function(box, scale = c(1, 1)) {
  # A rectangle in physical space becomes a quadrilateral in native space.
  # The closest point may lie on an edge, rather than at any corner.
  distances <- vapply(seq_len(nrow(box)), function(i) {
    corners <- ggchord_box_corners(box[i, , drop = FALSE])
    corners <- sweep(corners, 2L, scale, "*")
    next_corner <- corners[c(2L, 3L, 4L, 1L), , drop = FALSE]
    delta <- next_corner - corners
    along <- pmin(1, pmax(0, -rowSums(corners * delta) / pmax(rowSums(delta^2), 1e-30)))
    closest <- sqrt(min(rowSums((corners + delta * along)^2)))
    inside <- ggchord_point_in_polygon(0, 0, data.frame(x = corners[, 1L], y = corners[, 2L]))
    c(if (inside) 0 else closest, sqrt(max(rowSums(corners^2))))
  }, numeric(2))
  c(min(distances[1L, ]), max(distances[2L, ]))
}

ggchord_label_slots <- function(request, region, arrangement, frame, metrics, dimensions,
    center_radius) {
  strategy <- request$strategy
  anchor <- request$display
  normal <- request$normal
  tangent <- request$tangent
  side <- switch(strategy$side, negative = -1, positive = 1, both = c(1, -1))
  offset <- strategy$offset / 25.4
  if (region == "fixed") {
    xy <- anchor + normal * side * offset + tangent * strategy$along / 25.4
    return(data.frame(x = xy[1L], y = xy[2L], just = .5))
  }
  size <- dimensions[2L]
  step <- max(.65 / 25.4, size / 2)
  if (region == "on_feature") {
    along <- c(0, -.25, .25, -.6, .6) * max(dimensions[1L], step)
    xy <- matrix(anchor, nrow = length(along), ncol = 2, byrow = TRUE) + outer(along, tangent)
    return(data.frame(x = xy[, 1L], y = xy[, 2L], just = .5))
  }
  if (arrangement == "columns") {
    sign <- if (normal[1L] < 0) -1 else 1
    pitch <- max(.08, dimensions[2L] + strategy$padding / 25.4)
    y <- anchor[2L] + c(0, rep(seq_len(35L), each = 2L) * c(-1, 1)) * pitch
    rows <- expand.grid(y = y, extra = c(0, .10, .25, .5, .8))
    x <- sign * (frame$outer / metrics[1L] + max(.08, offset) + rows$extra)
    return(data.frame(x = x, y = rows$y, just = if (sign < 0) 1 else 0))
  }
  if (region == "adjacent") {
    reach <- min(.7, max(6 / 25.4, 4 * size))
    radial <- expand.grid(side = side, reach = offset + seq(0, reach, by = step))
    along <- c(0, -.65, .65, -1.4, 1.4) * min(max(size, dimensions[1L] / 4), .13)
  } else {
    edge <- frame[[if (region == "inside") "inner" else "outer"]]
    radial_scale <- sqrt(sum((normal * metrics)^2))
    boundary <- edge / radial_scale
    radius <- sqrt(sum(anchor^2))
    direction <- if (region == "inside") -1 else 1
    base <- max(offset, direction * (boundary - radius) + max(offset, size / 2))
    reach <- if (region == "inside") max(0, radius - base - center_radius / 25.4) else
      min(.8, max(.28, radius / 2))
    radial <- data.frame(side = direction, reach = seq(base, base + reach, by = step))
    along <- c(0, -.45, .45, -.9, .9, -1.6, 1.6, -2.5, 2.5) * min(max(size, dimensions[1L] / 3), .2)
  }
  slots <- merge(radial, data.frame(along = along), by = NULL, sort = FALSE)
  cost <- slots$reach + abs(slots$along) * 1.25 + ifelse(slots$side == side[1L], 0, .001)
  slots <- slots[order(cost), , drop = FALSE]
  xy <- matrix(anchor, nrow = nrow(slots), ncol = 2, byrow = TRUE) +
    outer(slots$side * slots$reach, normal)
  if (is.null(frame)) {
    xy <- xy + outer(slots$along, tangent)
  } else {
    radius <- sqrt(rowSums(xy^2))
    angle <- atan2(xy[, 2L], xy[, 1L]) + slots$along / pmax(radius, 1e-8)
    xy <- cbind(radius * cos(angle), radius * sin(angle))
    crossed <- drop(xy %*% normal) < 0
    xy[crossed, ] <- NA_real_
  }
  data.frame(x = xy[, 1L], y = xy[, 2L], just = .5)
}

ggchord_label_fit_variants <- function(text, initial_size, strategy, parse) {
  if (!is.finite(initial_size) || initial_size <= 0) ggchord_stop("Label size must be positive")
  wrapping <- strategy$fit %in% c("wrap", "wrap_shrink")
  shrinking <- strategy$fit %in% c("shrink", "wrap_shrink")
  if (parse && wrapping) ggchord_stop("Wrapping is unavailable for parsed label expressions")
  if (shrinking && strategy$min_size > initial_size)
    ggchord_stop("Minimum label size exceeds the initial size")
  wrapped <- if (wrapping) strwrap(text, width = strategy$wrap %||% 24)
  wrap_valid <- length(wrapped) && length(wrapped) <= (strategy$max_lines %||% Inf)
  wrapped <- if (wrap_valid) paste(wrapped, collapse = "\n")
  if (inherits(strategy, "LabelLayoutFixed") && wrapping) {
    if (!length(wrapped)) return(data.frame())
    return(data.frame(label = wrapped, size = initial_size, fit = "wrap"))
  }
  out <- data.frame(label = text, size = initial_size, fit = "none")
  if (wrap_valid && wrapped != text)
    out <- rbind(out, data.frame(label = wrapped, size = initial_size, fit = "wrap"))
  if (shrinking && strategy$min_size < initial_size) {
    sizes <- seq(initial_size, strategy$min_size, length.out = 6L)[-1L]
    label <- if (wrap_valid) wrapped else text
    out <- rbind(out, data.frame(label = label, size = sizes,
      fit = if (label == text) "shrink" else "wrap_shrink"))
  }
  out
}

ggchord_label_candidate <- function(request, slot, orientation, renderer, fontface, metrics,
    variant, dimensions, padding, arc_cache) {
  x <- slot$x
  y <- slot$y
  row <- request$row
  row$x <- x * metrics[1L]; row$y <- y * metrics[2L]
  row$hjust <- if (!is.na(row$hjust)) row$hjust else slot$just
  row$vjust <- if (!is.na(row$vjust)) row$vjust else .5
  row$size <- variant$size
  row$label <- variant$label
  row$fontface <- fontface
  angle <- switch(orientation, horizontal = 0, vertical = 90,
    normal = atan2(request$normal[2L], request$normal[1L]) * 180 / pi,
    atan2(request$tangent[2L], request$tangent[1L]) * 180 / pi)
  if (renderer == "arc")
    angle <- atan2(y, x) * 180 / pi + 90
  row$angle <- if (is.na(row$angle))
    ggchord_normalize_text_orientation(angle, row$hjust)$angle else row$angle
  row$.label_renderer <- renderer
  glyphs <- NULL
  if (renderer == "arc") {
    sample <- row
    sample$text_x <- x
    sample$text_y <- y
    sample$text_angle <- row$angle
    sample$text <- row$label
    sample$.ggchord_composite_label <- NULL
    arc <- ggchord_arc_text_layout(sample, units_per_inch = 1,
      box_padding = padding, line_metrics = arc_cache)
    box <- arc$boxes
    glyphs <- arc$glyphs[c("text_x", "text_y", "text_angle", "text")]
    glyphs$text_x <- glyphs$text_x * metrics[1L]
    glyphs$text_y <- glyphs$text_y * metrics[2L]
  } else {
    box <- ggchord_project_text_boxes(x, y, dimensions[1L], dimensions[2L],
      row$angle * pi / 180, row$hjust, row$vjust, 1, padding)
  }
  row$.label_glyphs <- list(glyphs)
  row$.label_boxes <- list(box)
  for (field in c("xmin", "xmax", "ymin", "ymax")) {
    select <- if (endsWith(field, "min")) min else max
    axis <- if (startsWith(field, "x")) 1L else 2L
    row[[paste0("bbox_", field)]] <- select(box[[field]]) * metrics[axis]
  }
  list(row = row, box = box)
}

ggchord_label_pick <- function(request, layout, resources, occupied) {
  strategy <- request$strategy
  frame <- ggchord_label_region_frame(request, layout, resources$metrics)
  own <- which(resources$polygon_owners %in% request$record$anchor_owner &
    resources$polygons_source_rows %in% request$matched)
  own_polygons <- lapply(resources$polygons[own], function(d) {
    d$source_row <- 1L
    d
  })
  rejected <- character()
  permitted_conflict <- NULL
  for (region in request$regions) {
    if (region == "on_feature" && !length(own_polygons)) {
      rejected[region] <- "no_owner_footprint"
      next
    }
    arrangement <- strategy$arrangement %||% "local"
    if (arrangement == "auto") arrangement <- if (region == "outside") "columns" else "local"
    orientation <- strategy$orientation
    if (orientation == "auto") orientation <- if (region == "outside") "horizontal" else "tangent"
    renderer <- if (region == "outside" && request$has_fill) "box" else "text"
    if (renderer == "text" && region %in% c("on_feature", "inside") &&
        request$kind == "feature" && orientation %in% c("feature", "tangent") &&
        !request$style_locked && !request$parse &&
        abs(diff(resources$metrics)) / max(resources$metrics) < .01) renderer <- "arc"
    if (renderer == "text" && region == "outside" && orientation == "horizontal" &&
        !request$parse && !request$style_locked &&
        all(!is.na(c(request$row$enzyme_label, request$row$coordinate_label))) &&
        all(nzchar(c(request$row$enzyme_label, request$row$coordinate_label))) &&
        identical(request$row$fontface, "plain"))
      renderer <- "site"
    size <- if (region == "outside") request$outer_size %||% request$row$size else request$row$size
    fontface <- request$row$fontface
    variants <- ggchord_label_fit_variants(request$row$label, size, strategy, request$parse)
    if (!nrow(variants)) {
      rejected[region] <- "wrap_limit"
      next
    }
    padding <- (strategy$padding %||% 0) / 2 / 25.4
    if (renderer == "box") padding <- padding + .47 / 25.4
    if (region == "on_feature") padding <- 0
    reason <- "search_budget"
    for (v in seq_len(nrow(variants))) {
      variant <- variants[v, , drop = FALSE]
      sample <- transform(request$row, text = variant$label, text_x = 0, text_y = 0,
        text_angle = 0, size = variant$size, fontface = fontface,
        .axis_plotmath = request$parse, hjust = .5, vjust = .5)
      sample$.ggchord_composite_label <- NULL
      if (renderer == "site" && identical(variant$label, request$row$label)) {
        sample$.ggchord_composite_label <- TRUE
        sample$enzyme_fontface <- "bold"
      } else if (renderer == "site") renderer <- "text"
      measured <- ggchord_text_boxes(sample, units_per_inch = 1)
      dimensions <- c(measured$w, measured$h)
      slots <- ggchord_label_slots(request, region, arrangement, frame, resources$metrics,
        dimensions, resources$center_radius)
      arc_cache <- if (renderer == "arc") new.env(parent = emptyenv())
      for (j in seq_len(nrow(slots))) {
        slot <- slots[j, , drop = FALSE]
        if (anyNA(slot)) next
        candidate <- ggchord_label_candidate(request, slot, orientation, renderer, fontface,
          resources$metrics, variant, dimensions, padding, arc_cache)
        box <- candidate$box
        corners <- ggchord_boxes_corners(box)
        if (!nrow(box) || any(!is.finite(corners))) next
        if (any(box$xmin < resources$xlim[1L] | box$xmax > resources$xlim[2L] |
            box$ymin < resources$ylim[1L] | box$ymax > resources$ylim[2L]) ||
            isTRUE(diff(range(corners[, 1L])) > resources$canvas[1L]) ||
            isTRUE(diff(range(corners[, 2L])) > resources$canvas[2L])) {
          reason <- "canvas_boundary"
          next
        }
        if (region %in% c("inside", "outside")) {
          radial <- ggchord_label_radial_distance(box, resources$metrics)
          if ((region == "inside" && radial[2L] > frame$inner) ||
              (region == "outside" && radial[1L] < frame$outer)) {
            reason <- "region_boundary"
            next
          }
        }
        if (!request$center && resources$center_circle > 0 &&
            ggchord_label_radial_distance(box)[1L] < resources$center_circle / 25.4) {
          reason <- "center_reserve"
          next
        }
        contained <- region %in% c("fixed", "on_feature") && length(own_polygons) &&
          ggchord_feature_contains_label(box, own_polygons, 1L)
        if (region == "on_feature" && !contained) {
          reason <- "owner_footprint"
          next
        }
        if (ggchord_boxes_overlap_any(box, resources$static_boxes)) {
          reason <- "fixed_resource"
          next
        }
        obstacles <- if (contained) setdiff(seq_along(resources$polygons), own) else
          seq_along(resources$polygons)
        if (ggchord_boxes_hit_features(box, resources$polygons[obstacles],
            bounds = resources$polygon_bounds[obstacles, , drop = FALSE], tol = 1e-7) ||
            ggchord_inner_leader_hits(resources$backbones, box)) {
          reason <- "geometry_obstacle"
          next
        }
        conflicts <- if (nrow(occupied)) {
          bounds <- c(min(box$xmin), max(box$xmax), min(box$ymin), max(box$ymax))
          possible <- occupied$xmin < bounds[2L] & occupied$xmax > bounds[1L] &
            occupied$ymin < bounds[4L] & occupied$ymax > bounds[3L]
          crowded <- occupied[possible, , drop = FALSE]
          if (nrow(crowded)) crowded[vapply(seq_len(nrow(crowded)), function(i)
            ggchord_boxes_overlap_any(box, crowded[i, , drop = FALSE]), logical(1)), , drop = FALSE]
        }
        candidate$region <- region
        candidate$arrangement <- arrangement
        candidate$fit <- variant$fit
        candidate$contained <- contained
        candidate$rejected <- rejected
        candidate$conflicts <- unique(conflicts$request_id)
        if (!NROW(conflicts)) return(candidate)
        reason <- "text_collision"
        if (is.null(permitted_conflict) && request$allow_overlap &&
            all(conflicts$allow_overlap)) permitted_conflict <- candidate
      }
    }
    rejected[region] <- reason
  }
  if (!is.null(permitted_conflict)) return(permitted_conflict)
  reason <- tail(rejected, 1L)
  if (!identical(request$regions, "fixed") && !reason %in% c("no_owner_footprint", "wrap_limit"))
    reason <- "search_budget"
  list(rejected = rejected, reason = unname(reason))
}

ggchord_label_resolved_geometry <- function(request, candidate, layout, resources) {
  row <- candidate$row
  row$.label_over_feature <- candidate$contained
  row$.perimeter_callout <- candidate$region == "outside"
  row$annotation_side <- switch(candidate$region, inside = "inner", outside = "outer", NA_character_)
  row$label_text_original <- request$row$label
  row$label_size_requested <- if (candidate$region == "outside")
    request$outer_size %||% request$row$size else request$row$size
  row$label_size_final <- row$size
  row$label_fit_reason <- candidate$fit
  row$label_status <- if (length(candidate$conflicts)) "overlap_allowed" else "visible"
  row$.label_leaders <- list(NULL)
  if (row$.label_renderer == "site") {
    row$.ggchord_composite_label <- TRUE
    row$label_order <- if (row$x < 0) "position_enzyme" else "enzyme_position"
  }
  metrics <- resources$metrics
  display <- request$display
  attachment <- display
  text <- c(row$x, row$y) / metrics
  if (request$leader == "none" || request$center || candidate$contained ||
      (request$leader == "auto" && candidate$region == "fixed") ||
      sum((text - display)^2) < 1e-12)
    return(list(draw = row, attachment = rep(NA_real_, 2L)))
  if (request$kind == "feature" && isTRUE(layout$circular) &&
      !request$anchor %in% c("head", "tail")) {
    own <- which(resources$polygon_owners %in% request$record$anchor_owner &
      resources$polygons_source_rows %in% request$matched)
    polygons <- lapply(resources$polygons[own], function(d) {
      d$source_row <- 1L
      d
    })
    outward <- sum((text - display) * request$normal) > 0
    rooted <- ggchord_feature_label_attachment(data.frame(anchor_x = display[1L],
      anchor_y = display[2L], source_row = 1L), polygons, outward, 1)
    attachment <- c(rooted$anchor_x, rooted$anchor_y)
  }
  root <- data.frame(anchor_x = attachment[1L], anchor_y = attachment[2L],
    text_x = text[1L], text_y = text[2L])
  line <- ggchord_domain_leader_route(root, candidate$box, 1,
    request$leader == "elbow" || (request$leader == "auto" && candidate$arrangement == "columns"))
  if (!NROW(line)) return(list(draw = row, attachment = attachment * metrics))
  visible <- (line$x1 - line$x0)^2 + (line$y1 - line$y0)^2 > 1e-12
  line <- line[visible, , drop = FALSE]
  leader <- row[rep(1L, nrow(line)), , drop = FALSE]
  leader$x <- line$x0 * metrics[1L]; leader$y <- line$y0 * metrics[2L]
  leader$xend <- line$x1 * metrics[1L]; leader$yend <- line$y1 * metrics[2L]
  leader$.component <- "leader"
  list(draw = rbind(row, leader), attachment = attachment * metrics)
}

ggchord_solve_domain_labels <- function(plot, layout, groups, inputs) {
  requests <- lapply(names(groups), function(id) {
    layer <- plot$layers[[groups[[id]][1L]]]
    p <- layer$ggchord_params
    owner <- p$anchor_layer
    component <- p$anchor_component
    target <- if (!is.null(owner)) inputs[[owner]][[component]]
    geometry <- if (!is.null(owner)) layout$layer_geometry[[owner]][[component]]
    ggchord_label_requests(layer, inputs[[id]]$domain_label, plot, layout, target, geometry)
  })
  requests <- unlist(requests, recursive = FALSE)
  if (!length(requests)) return(layout)
  ids <- make.unique(vapply(requests, function(r) r$record$request_id, character(1)), sep = "/")
  for (i in seq_along(requests)) {
    requests[[i]]$row$request_id <- ids[i]
    requests[[i]]$record$request_id <- ids[i]
  }
  center <- vapply(requests, `[[`, logical(1), "center")
  priority <- vapply(requests, `[[`, numeric(1), "priority")
  freedom <- vapply(requests, function(r)
    if (identical(r$regions, "fixed")) 0L else length(r$regions), integer(1))
  order <- order(!center, -priority, freedom, ids, method = "radix")
  metrics <- ggchord_annotation_metric(layout) * 25.4
  resources <- ggchord_label_hard_resources(plot, layout, metrics)
  reserves <- ggchord_label_center_resources(plot, layout)
  resources$center_circle <- reserves$circle_mm
  resources$center_radius <- reserves$radius_mm
  solve <- function(sequence) {
    fixed <- resources
    occupied <- ggchord_text_boxes(data.frame())
    chosen <- vector("list", length(requests))
    for (i in sequence) {
      candidate <- ggchord_label_pick(requests[[i]], layout, fixed, occupied)
      chosen[[i]] <- candidate
      if (center[i]) {
        if (is.null(candidate$row)) ggchord_stop("Required centre label '", ids[i],
          "' has no legal placement: ", candidate$reason)
        box <- candidate$box
        padding <- ggchord_annotation_policy(plot)$center_padding / 25.4
        box$ow <- box$ow + padding * 2
        box$oh <- box$oh + padding * 2
        box$xmin <- box$xmin - padding; box$xmax <- box$xmax + padding
        box$ymin <- box$ymin - padding; box$ymax <- box$ymax + padding
        fixed$static_boxes <- ggchord_rbind_fill(list(fixed$static_boxes, box))
      } else if (NROW(candidate$box)) {
        box <- candidate$box
        box$request_id <- ids[i]
        box$allow_overlap <- requests[[i]]$allow_overlap
        occupied <- ggchord_rbind_fill(list(occupied, box))
      }
    }
    chosen
  }
  choices <- solve(order)
  unplaced <- which(vapply(choices, function(x) is.null(x$row), logical(1)))
  # Retry a small number of blocked requests earlier in their own priority group.
  # Higher priority and required content retain precedence in every arrangement.
  utility <- function(choices) {
    legal <- !vapply(choices, function(x) is.null(x$row), logical(1))
    rank <- vapply(which(legal), function(i)
      match(choices[[i]]$region, requests[[i]]$regions), integer(1))
    c(sum(legal), -sum(rank), -sum(lengths(lapply(choices, `[[`, "conflicts"))))
  }
  score <- utility(choices)
  for (i in head(order[order %in% unplaced & !center[order] & freedom[order] > 0], 2L)) {
    first <- !center & priority == priority[i] & freedom > 0
    peers <- which(first[order])
    if (length(peers) < 2L || order[peers[1L]] == i) next
    sequence <- order
    sequence[peers] <- c(i, setdiff(order[peers], i))
    trial <- solve(sequence)
    value <- utility(trial)
    change <- which(value != score)[1L]
    if (!is.na(change) && value[change] > score[change]) {
      choices <- trial
      score <- value
    }
  }
  conflicts <- lapply(choices, `[[`, "conflicts")
  for (i in seq_along(conflicts)) if (length(conflicts[[i]]))
    for (j in match(conflicts[[i]], ids)) choices[[j]]$conflicts <- unique(c(choices[[j]]$conflicts, ids[i]))

  rendered <- vector("list", length(requests))
  positions <- vector("list", length(requests))
  for (i in seq_along(requests)) {
    request <- requests[[i]]
    selected <- choices[[i]]
    record <- request$record
    fit <- NA_character_
    attachment <- rep(NA_real_, 2L)
    text <- c(x = NA_real_, y = NA_real_, angle = NA_real_)
    if (is.null(selected$row)) {
      strategy <- request$strategy
      status <- if (identical(strategy$overflow, "hide")) "hidden_overflow" else
        if (identical(strategy$overlap, "hide") &&
            any(selected$rejected %in% "text_collision")) "hidden_overlap" else "unplaced"
      region <- renderer <- NA_character_
      reason <- selected$reason
      # A hidden source still contributes its original visual mappings once.
      row <- request$row
      row$.component <- "hidden_label"
      row$label_status <- status
      row$hjust <- row$vjust <- .5
      row$angle <- 0
      rendered[[i]] <- row
    } else {
      geometry <- ggchord_label_resolved_geometry(request, selected, layout, resources)
      rendered[[i]] <- geometry$draw
      attachment <- geometry$attachment
      text <- c(x = selected$row$x, y = selected$row$y, angle = selected$row$angle)
      region <- selected$region
      renderer <- selected$row$.label_renderer
      fit <- selected$fit
      status <- if (length(selected$conflicts)) "overlap_allowed" else "placed"
      reason <- NA_character_
    }
    record$selected_region <- region
    record$renderer <- renderer
    record$fit_applied <- fit
    record$status <- status
    record$reason_code <- reason
    record$fallback_reason <- if (!is.na(region) && region != request$regions[1L])
      paste(names(selected$rejected), selected$rejected, sep = ":", collapse = ", ") else NA_character_
    record$conflict_owners <- list(unique(vapply(requests[match(selected$conflicts, ids)],
      function(r) r$record$owner_layer, character(1))))
    record$candidate_rejections <- list(selected$rejected)
    record$leader_attachment <- list(list(x = attachment[1L], y = attachment[2L], angle = NA_real_))
    record$text_position <- list(as.list(text))
    record$measurement_status <- ggchord_render_context()$status %||% "estimated"
    record$termination_reason <- if (status == "unplaced") reason else "selected"
    positions[[i]] <- record
  }
  owners <- vapply(requests, function(r) r$record$owner_layer, character(1))
  for (id in names(groups)) {
    draw <- ggchord_rbind_fill(rendered[owners == id]) %||% ggchord_label_empty()
    layout$layer_geometry[[id]]$domain_label <- ggchord_attach_input_columns(draw, inputs[[id]]$domain_label)
  }
  layout$annotation_positions <- ggchord_rbind_fill(positions)
  layout$layer_geometry <- ggchord_mark_leader_crossings(layout$layer_geometry, layout)
  for (id in names(groups)) {
    data <- layout$layer_geometry[[id]]$domain_label
    lines <- which(data$.component %in% "leader")
    if (!length(lines)) next
    leader_fields <- c("x", "y", "xend", "yend", ".leader_crosses_backbone", ".leader_crosses_text")
    leaders <- split(data[lines, leader_fields, drop = FALSE], data$request_id[lines])
    data$.label_leaders <- unname(leaders[data$request_id])
    layout$layer_geometry[[id]]$domain_label <- data
  }
  layout
}

ggchord_annotation_finish <- function(layout, policy) {
  positions <- layout$annotation_positions
  if (!NROW(positions)) return(invisible(NULL))
  failed <- which(positions$status == "unplaced")
  if (!length(failed)) return(invisible(NULL))
  reason <- table(positions$reason_code[failed])
  total <- paste(names(reason), as.integer(reason), sep = "=", collapse = ", ")
  message <- paste0(length(failed), " annotation request(s) unplaced (", total, "). Examples: ",
    paste(head(positions$request_id[failed], 3L), collapse = ", "),
    ". Increase the canvas, allow another fallback region, or select fewer labels.")
  if (policy$on_failure == "error") ggchord_abort(message,
    class = "ggchord_annotation_error", positions = positions, call = NULL)
  warning(message, call. = FALSE)
  invisible(NULL)
}
