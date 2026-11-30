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
    # Cut boundaries are interbase coordinates; the recognition-site residue
    # remains the anchor for an ordinary Site. Never substitute that residue
    # for a documented cleavage boundary when following a Cut owner.
    cut_anchor <- identical(p$anchor_location, "cut")
    if (cut_anchor) {
      top <- source$cut_top %||% rep(NA_real_, nrow(source))
      bottom <- source$cut_bottom %||% rep(NA_real_, nrow(source))
      pos <- ifelse(is.na(top), bottom, top)
      if (anyNA(pos)) ggchord_stop("A Cut label requires a documented cleavage boundary")
    }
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
  minimum <- if (kind == "sequence" || (kind == "site" && isTRUE(cut_anchor))) 0 else 1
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
  body <- match(matched, target_geometry$source_row)
  normal_offset <- rep(0, nrow(input))
  position <- p$feature_position
  controls <- input
  if (isTRUE(p$anchor_default_data)) {
    declared <- names(layer$ggchord_input_mapping)
    if (isTRUE(layer$inherit.aes)) declared <- union(declared, names(plot$mapping))
    # Owner controls describe the body, not this label request. A label may
    # explicitly map its own priority while following the same source table.
    controls[setdiff(intersect(names(controls), ggchord_position_controls), declared)] <- NULL
  }
  independent_offset <- is.null(target) && ggchord_local_position(position) &&
    identical(position$strategy, "feature_offset")
  ggchord_validate_position_controls(controls, c("position_priority",
    if (independent_offset) "position_offset"), paste0("Label layer '", layer$ggchord_layer_id, "'"))
  priority <- controls$position_priority %||% rep(0, nrow(input))
  if (!is.numeric(priority) || any(!is.finite(priority)))
    ggchord_stop("Label position_priority must contain finite numbers")
  if (is.null(target) && ggchord_local_position(position))
    normal_offset <- ggchord_position_values(position, "offset", input, layout)
  if (independent_offset && !is.null(controls$position_offset)) {
    override <- !is.na(controls$position_offset)
    normal_offset[override] <- controls$position_offset[override]
  }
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
    if (kind == "site" && !isTRUE(cut_anchor) && !is.null(target_geometry$anchor_x)) {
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
    source_pos <- if (kind == "site" && isTRUE(cut_anchor)) {
      field <- if (!is.na((source$cut_top %||% rep(NA_real_, nrow(source)))[i])) "cut_top" else "cut_bottom"
      source[[paste0(".window_source_", field)]][i] %||% pos[i]
    } else source$.window_source_pos[i] %||% pos[i]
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
    row$.leader_policy <- p$leader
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
      position_priority = priority[i],
      normal_offset_mm = if (is.null(target)) normal_offset[i] else
        sqrt(sum((display - xy)^2)) * 25.4 * sign(sum((display-xy) * normal)),
      anchor_owner = owner %||% NA_character_)
    record$source_members <- list(unique(unlist(members, use.names = FALSE)))
    record$source_anchor <- list(list(accver = reference, pos = source_pos,
      anchor = anchor, kind = kind,
      coordinate_type = if (kind == "site" && isTRUE(cut_anchor)) "interbase" else "residue"))
    record$display_anchor <- list(list(x = row$x, y = row$y, angle = NA_real_))
    record$resolved_label_layout <- list(strategy)
    record$candidate_regions <- list(regions)
    list(row = row, record = record, xy = xy, display = display, normal = normal,
      tangent = tangent, strategy = strategy, regions = regions, priority = priority[i],
      matched = original, center = center, kind = kind, has_fill = styles$has_fill[i],
      outer_size = p$outer_size, leader = p$leader, anchor = anchor, role = p$anchor_role,
      fontface_explicit = !is.null(p$text_style$fontface) ||
        "fontface" %in% names(layer$ggchord_input_mapping) ||
        (isTRUE(layer$inherit.aes) && "fontface" %in% names(plot$mapping)),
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
  resources <- list(polygons = polygons, polygon_bounds = ggchord_polygon_bounds(polygons),
    polygon_owners = vapply(polygons, function(p) p$.label_polygon_owner[1L], character(1)),
    polygons_source_rows = vapply(polygons, function(p) as.integer(p$source_row[1L]), integer(1)),
    backbones = ggchord_rbind_fill(backbones) %||% data.frame(),
    static_boxes = boxes, xlim = x / metrics[1L], ylim = y / metrics[2L],
    canvas = ggchord_render_dimensions() / 25.4, metrics = metrics)
  ggchord_sankey_label_limits(plot, layout, resources)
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

# The established perimeter solver now proposes candidates directly from
# logical requests. No temporary Geom, source-table split or legacy registry
# becomes an alternative source of final positions.
ggchord_label_outer_seeds <- function(requests, layout, resources) {
  eligible <- vapply(requests, function(r) identical(r$regions[1L], "outside") &&
    r$strategy$orientation %in% c("auto", "horizontal") && !r$style_locked, logical(1))
  if (!any(eligible) || !isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(list())
  rows <- requests[eligible]
  key <- enc2utf8(vapply(rows, function(r) r$row$request_id, character(1)))
  rows <- rows[order(key, method = "radix")]
  tasks <- ggchord_rbind_fill(lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    d <- r$row
    d$id <- d$request_id; d$row <- d$source <- i
    d$root_x <- d$x; d$root_y <- d$y
    d$text <- d$label; d$text_x <- d$x; d$text_y <- d$y; d$text_angle <- 0
    d$hjust <- d$vjust <- .5
    d$size <- r$outer_size %||% d$size
    if (r$kind == "feature" && !r$fontface_explicit) d$fontface <- "bold"
    d$.ggchord_composite_label <- r$kind == "site" &&
      !anyNA(c(d$enzyme_label, d$coordinate_label)) && d$fontface == "plain"
    d$enzyme_fontface <- "bold"
    d$kind <- if (r$kind == "site") "restriction" else
      if (identical(r$role, "primer")) "primer" else "feature"
    d$label_order <- if (d$x < 0) "position_enzyme" else "enzyme_position"
    d$column_only <- identical(r$strategy$arrangement, "columns")
    d$preserve_text <- TRUE
    d
  }))
  metric <- mean(resources$metrics)
  padding <- max(vapply(rows, function(r) r$strategy$padding, numeric(1))) / (2 * 25.4)
  boxes <- ggchord_text_boxes(tasks, units_per_inch = metric, box_padding = padding)
  tasks$w <- boxes$bw; tasks$h <- boxes$bh
  callout <- tasks$kind == "feature" & vapply(rows, `[[`, logical(1), "has_fill")
  tasks$w[callout] <- tasks$w[callout] + 2 * .47 / 25.4 * metric
  tasks$h[callout] <- tasks$h[callout] + 2 * .47 / 25.4 * metric
  tasks$pack_w <- tasks$w * ifelse(tasks$kind == "restriction", 1.16, 1.08) + .012
  tasks$side <- mapply(ggchord_perimeter_side, tasks$root_x, tasks$root_y, USE.NAMES = FALSE)
  radius <- sqrt(tasks$root_x^2 + tasks$root_y^2)
  tasks$direction_x <- tasks$root_x / pmax(radius, 1e-8)
  tasks$direction_y <- tasks$root_y / pmax(radius, 1e-8)
  canvas <- ggchord_render_dimensions()
  out <- list()
  for (at in split(seq_along(rows), tasks$accver)) {
    local <- tasks[at, , drop = FALSE]
    side_width <- vapply(c(FALSE, TRUE), function(right)
      max(c(0, local$w[(local$root_x >= 0) == right])), numeric(1))
    reserve <- 1.1 * sum(side_width) / metric * 25.4
    local$compact_fan <- all(is.finite(canvas)) && reserve + .6 * canvas[2L] <= canvas[1L]
    frame <- ggchord_label_region_frame(rows[[at[1L]]], layout, resources$metrics)
    proposed <- ggchord_perimeter_candidates(local, frame$outer, metric, canvas)
    for (i in seq_len(nrow(proposed))) {
      d <- proposed[i, , drop = FALSE]
      out[[d$id]] <- data.frame(x = d$target_x / resources$metrics[1L],
        y = d$target_y / resources$metrics[2L], just = .5, vjust = .5,
        arrangement = if (d$column_only) "columns" else "local",
        route_x = d$route_x / resources$metrics[1L], route_y = d$route_y / resources$metrics[2L],
        edge_x = d$edge_x / resources$metrics[1L], edge_y = d$edge_y / resources$metrics[2L],
        along_axis = if (d$side %in% c("left", "right")) 2L else 1L)
    }
  }
  out
}

# Radial intervals of the actual drawn bands, keyed by reference instance.
# Keep separate bands distinct where there is real room between outlines.
ggchord_label_inner_tracks <- function(layout, resources) {
  if (!isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(list())
  bands <- ggchord_rbind_fill(lapply(resources$polygons, function(polygon) {
    id <- as.character(polygon$accver[1L])
    if (!length(id) || is.na(id)) return(NULL)
    normal <- polygon$normal_offset[1L]
    owner <- polygon$.label_polygon_owner[1L]
    if (!length(normal) && !startsWith(owner, "track:")) return(NULL)
    radial <- range(sqrt(polygon$x^2 + polygon$y^2))
    if (any(!is.finite(radial))) return(NULL)
    data.frame(id = id, band = paste(owner, normal %||% "", sep = "/"),
      inner = radial[1L], outer = radial[2L])
  }))
  if (!NROW(bands)) return(list())
  lapply(split(bands, bands$id), function(rows) {
    edges <- lapply(split(rows, rows$band), function(band)
      c(inner = min(band$inner), outer = max(band$outer)))
    edges <- do.call(rbind, edges)
    edges <- edges[order(edges[, "inner"]), , drop = FALSE]
    before <- cummax(edges[, "outer"])
    at <- which(edges[-1L, "inner"] > head(before, -1L))
    cbind(inner = c(0, before[at], tail(before, 1L)),
      outer = c(edges[1L, "inner"], edges[at + 1L, "inner"], Inf))
  })
}

ggchord_label_inner_depth <- function(request, radius) {
  # Give exterior fallback a chance before an automatic interior label
  # migrates far from its owner. Explicit inward-only requests keep the
  # larger available disk.
  strategy <- request$strategy
  if (request$kind == "feature" && strategy$side == "both" &&
      strategy$orientation == "auto" && "outside" %in% request$regions &&
      !isTRUE(request$allow_deep_inside)) min(22 / 25.4, .43 * radius) else Inf
}

ggchord_label_inner_corridors <- function(request, radius, limit, center, band,
    dimensions, side, offset, depth) {
  if (!NROW(band)) return(data.frame(side = numeric(), reach = numeric()))
  padding <- request$strategy$padding / 25.4
  # Use the measured word height and reserve a small visible clearance on
  # both surfaces. The final glyph footprint still decides feasibility.
  extent <- (dimensions[2L] + padding) / 2 + .25 / 25.4
  inner <- pmax(band[, "inner"] + extent, center + extent, radius - depth)
  outer <- pmin(band[, "outer"] - extent, limit - extent)
  pitch <- max(1 / 25.4, dimensions[2L] + padding + .4 / 25.4)
  values <- unlist(Map(function(lo, hi) {
    if (hi < lo) return(numeric())
    nearest_in <- min(hi, radius - offset)
    nearest_out <- max(lo, radius + offset)
    room <- function(start, end, direction) {
      if (direction * (end - start) < 0) return(numeric())
      count <- min(9L, floor(abs(end - start) / pitch))
      c(start + direction * pitch * seq.int(0L, count), (start + end) / 2)
    }
    c(if (-1 %in% side) room(nearest_in, lo, -1),
      if (1 %in% side) room(nearest_out, hi, 1))
  }, inner, outer), use.names = FALSE)
  data.frame(side = ifelse(values <= radius, -1, 1), reach = abs(values - radius))
}

ggchord_label_inner_neighbours <- function(requests, sequence) {
  at <- sequence[vapply(requests[sequence], function(r)
    r$kind == "feature" && r$leader == "auto" && "inside" %in% r$regions, logical(1))]
  if (length(at) < 2L) return(list())
  position <- do.call(rbind, lapply(requests[at], `[[`, "display"))
  angles <- atan2(position[, 2L], position[, 1L])
  bands <- paste(vapply(requests[at], function(r) r$row$accver, character(1)),
    round(sqrt(rowSums(position^2)), 6L), sep = "/")
  out <- lapply(seq_along(at), function(i) {
    later <- which(seq_along(at) > i & bands == bands[i])
    delta <- angles[later] - angles[i]
    delta <- atan2(sin(delta), cos(delta))
    lapply(c(-1, 1), function(side) {
      nearby <- which(side * delta > 1e-8 & side * delta <= .45)
      if (!length(nearby)) return(NULL)
      closest <- nearby[which.min(abs(delta[nearby]))]
      c(angle = abs(delta[closest]), reserve = requests[[at[later[closest]]]]$row$size / 25.4)
    })
  })
  setNames(out, vapply(requests[at], function(r) r$row$request_id, character(1)))
}

ggchord_label_inner_slide <- function(slots, radius, width, neighbour) {
  if (!length(neighbour)) return(slots)
  shallow <- slots$along == 0 & slots$side < 0 &
    slots$reach <= min(c(Inf, slots$reach[slots$side < 0])) + 1e-8
  if (!any(shallow)) return(slots)
  near <- slots[shallow, , drop = FALSE]
  at <- radius - near$reach
  available <- function(i) {
    data <- neighbour[[i]]
    if (is.null(data)) Inf else at * data[["angle"]] - data[["reserve"]]
  }
  low <- width / 2 - available(1L)
  high <- available(2L) - width / 2
  shift <- ifelse(low <= high, pmax(low, pmin(0, high)), (low + high) / 2)
  near$along <- pmax(-.44 * width, pmin(.44 * width, shift))
  keep <- is.finite(near$along) & abs(near$along) > .2 / 25.4
  rbind(near[keep, , drop = FALSE], slots)
}

ggchord_label_slots <- function(request, region, arrangement, frame, metrics, dimensions,
    center_radius, inner_tracks = NULL, inner_neighbours = NULL) {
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
    xy <- if (is.null(frame)) {
      matrix(anchor, nrow = length(along), ncol = 2, byrow = TRUE) + outer(along, tangent)
    } else {
      radial <- sqrt(sum((anchor * metrics)^2))
      angle <- atan2(anchor[2L] * metrics[2L], anchor[1L] * metrics[1L]) +
        along * sqrt(sum((tangent * metrics)^2)) / max(radial, 1e-8)
      cbind(radial * cos(angle) / metrics[1L], radial * sin(angle) / metrics[2L])
    }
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
    depth <- if (region == "inside") ggchord_label_inner_depth(request, radius) else Inf
    reach <- if (region == "inside") max(0, min(radius - base - center_radius / 25.4,
        depth - base)) else
      min(.8, max(.28, radius / 2))
    inward <- if (base <= depth) seq(base, base + reach, by = step) else numeric()
    radial <- data.frame(side = rep(direction, length(inward)), reach = inward)
    # Region constrains the entire footprint, not the direction from an
    # already displaced owner. An inner-lane label can use the corridor on
    # either side of its feature while still remaining completely inside.
    reverse_room <- if (region == "inside") boundary - radius - size / 2 else
      radius - boundary - size / 2
    if (reverse_room >= offset) radial <- rbind(radial,
      data.frame(side = -direction, reach = seq(offset, reverse_room, by = step)))
    radial <- radial[radial$side %in% side, , drop = FALSE]
    if (region == "inside") radial <- rbind(
      ggchord_label_inner_corridors(request, radius, boundary, center_radius / 25.4,
        inner_tracks, dimensions, side, offset, depth), radial)
    radial <- unique(radial)
    along <- c(0, -.45, .45, -.9, .9, -1.6, 1.6, -2.5, 2.5) * min(max(size, dimensions[1L] / 3), .2)
  }
  slots <- merge(radial, data.frame(along = along), by = NULL, sort = FALSE)
  preferred <- if (region == "inside" && strategy$side == "both") -1 else side[1L]
  cost <- slots$reach + abs(slots$along) * 1.25 + ifelse(slots$side == preferred, 0, .001)
  slots <- slots[order(cost), , drop = FALSE]
  if (region == "inside" && request$leader == "auto")
    slots <- ggchord_label_inner_slide(slots, sqrt(sum(anchor^2)),
      dimensions[1L], inner_neighbours)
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
  widths <- strategy$wrap %||% 24
  if (wrapping && !inherits(strategy, "LabelLayoutFixed"))
    widths <- unique(pmax(1L, c(widths, floor(widths * c(.75, .5, .35)))))
  wrapped <- if (wrapping) lapply(widths, function(width) strwrap(text, width = width)) else list()
  wrapped <- Filter(function(lines) length(lines) &&
    length(lines) <= (strategy$max_lines %||% Inf), wrapped)
  wrapped <- unique(vapply(wrapped, paste, collapse = "\n", character(1)))
  if (inherits(strategy, "LabelLayoutFixed") && wrapping) {
    if (!length(wrapped)) return(data.frame())
    return(data.frame(label = wrapped[1L], size = initial_size, fit = "wrap"))
  }
  out <- data.frame(label = text, size = initial_size, fit = "none")
  alternatives <- setdiff(wrapped, text)
  if (length(alternatives))
    out <- rbind(out, data.frame(label = alternatives, size = initial_size, fit = "wrap"))
  if (shrinking && strategy$min_size < initial_size) {
    sizes <- seq(initial_size, strategy$min_size, length.out = 6L)[-1L]
    candidates <- expand.grid(label = unique(c(text, wrapped)), size = sizes,
      stringsAsFactors = FALSE)
    candidates$fit <- ifelse(candidates$label == text, "shrink", "wrap_shrink")
    out <- rbind(out, candidates)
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
  row$vjust <- if (!is.na(row$vjust)) row$vjust else slot$vjust %||% .5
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
    # A footprint covering the same turn twice is not a legal arc label,
    # even when each individual glyph clears every external obstacle.
    lines <- strsplit(variant$label, "\n", fixed = TRUE)[[1L]]
    line <- arc$glyphs$.arc_line %||% rep(1L, nrow(arc$glyphs))
    radius <- sqrt(arc$glyphs$text_x^2 + arc$glyphs$text_y^2)
    winding <- vapply(seq_along(lines), function(i) {
      m <- arc_cache$lines[[lines[i]]]
      length(m$total) && any(line == i) && m$total >= 2 * pi * min(radius[line == i])
    }, logical(1))
    if (any(winding)) return(list(reason = "arc_self_overlap"))
    self_boxes <- arc$boxes
    self_boxes$ow <- pmax(0, self_boxes$ow - 2 * padding)
    self_boxes$oh <- pmax(0, self_boxes$oh - 2 * padding)
    visible <- which(arc$visible)
    for (i in head(visible, -1L)) {
      peers <- visible[visible > i + 1L]
      if (length(peers) && ggchord_boxes_overlap_any(self_boxes[i, , drop = FALSE],
          self_boxes[peers, , drop = FALSE])) return(list(reason = "arc_self_overlap"))
    }
    box <- arc$boxes
    glyphs <- arc$glyphs[c("text_x", "text_y", "text_angle", "text")]
    glyphs$text_x <- glyphs$text_x * metrics[1L]
    glyphs$text_y <- glyphs$text_y * metrics[2L]
  } else {
    box <- ggchord_project_text_boxes(x, y, dimensions[1L], dimensions[2L],
      row$angle * pi / 180, row$hjust, row$vjust, 1, padding)
  }
  row$.label_glyphs <- list(glyphs)
  box$.route_padding <- max(0, padding - if (renderer == "box") .47 / 25.4 else 0)
  row$.label_boxes <- list(box)
  for (field in c("xmin", "xmax", "ymin", "ymax")) {
    select <- if (endsWith(field, "min")) min else max
    axis <- if (startsWith(field, "x")) 1L else 2L
    row[[paste0("bbox_", field)]] <- select(box[[field]]) * metrics[axis]
  }
  list(row = row, box = box)
}

ggchord_label_route_boxes <- function(boxes) {
  if (!NROW(boxes)) return(boxes)
  padding <- boxes$.route_padding %||% 0
  boxes$ow <- pmax(0, boxes$ow - 2 * padding)
  boxes$oh <- pmax(0, boxes$oh - 2 * padding)
  boxes
}

ggchord_label_hard_failure <- function(request, box, region, frame, resources,
    exempt = integer()) {
  if (!nrow(box)) return("geometry_obstacle")
  corners <- ggchord_boxes_corners(box)
  if (any(!is.finite(corners))) return("geometry_obstacle")
  if (any(box$xmin < resources$xlim[1L] | box$xmax > resources$xlim[2L] |
      box$ymin < resources$ylim[1L] | box$ymax > resources$ylim[2L]) ||
      isTRUE(diff(range(corners[, 1L])) > resources$canvas[1L]) ||
      isTRUE(diff(range(corners[, 2L])) > resources$canvas[2L]))
    return("canvas_boundary")
  if (region %in% c("inside", "outside")) {
    radial <- ggchord_label_radial_distance(box, resources$metrics)
    if ((region == "inside" && radial[2L] > frame$inner) ||
        (region == "outside" && radial[1L] < frame$outer))
      return("region_boundary")
  }
  if (!request$center && resources$center_circle > 0 &&
      ggchord_label_radial_distance(box)[1L] < resources$center_circle / 25.4)
    return("center_reserve")
  if (ggchord_boxes_overlap_any(box, resources$static_boxes)) return("fixed_resource")
  obstacles <- if (length(exempt)) setdiff(seq_along(resources$polygons), exempt) else
    seq_along(resources$polygons)
  if (ggchord_boxes_hit_features(box, resources$polygons[obstacles],
      bounds = resources$polygon_bounds[obstacles, , drop = FALSE], tol = 1e-7) ||
      ggchord_inner_leader_hits(resources$backbones, box))
    return("geometry_obstacle")
  NULL
}

ggchord_label_leader_lateral <- function(route, normal) {
  sum(abs((route$x1 - route$x0) * normal[2L] - (route$y1 - route$y0) * normal[1L]))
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
  routed_best <- NULL
  for (region in request$regions) {
    if (region == "on_feature" && !length(own_polygons)) {
      rejected[region] <- "no_owner_footprint"
      next
    }
    arrangement <- strategy$arrangement %||% "local"
    if (arrangement == "auto") arrangement <- "local"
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
    if (region == "outside" && request$kind == "feature" && !request$fontface_explicit)
      fontface <- "bold"
    variants <- ggchord_label_fit_variants(request$row$label, size, strategy, request$parse)
    if (!nrow(variants)) {
      rejected[region] <- "wrap_limit"
      next
    }
    padding <- (strategy$padding %||% 0) / 2 / 25.4
    if (renderer == "box") padding <- padding + .47 / 25.4
    if (region == "on_feature") padding <- 0
    reason <- "search_budget"
    region_route <- FALSE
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
        dimensions, resources$center_radius, resources$inner_tracks[[request$row$accver]],
        resources$inner_neighbours[[request$row$request_id]])
      slots$vjust <- .5
      slots$arrangement <- arrangement
      slots$route_x <- slots$route_y <- NA_real_
      slots$edge_x <- slots$edge_y <- NA_real_
      slots$along_axis <- NA_integer_
      seed <- resources$outer_seeds[[request$row$request_id]]
      if (region == "outside" && !is.null(seed)) {
        spread <- expand.grid(radial = c(0, .08, .18, .35, .6), along = c(0, -1, 1, -2, 2))
        spread <- spread[order(spread$radial + abs(spread$along) * dimensions[2L]), ]
        proposals <- seed[rep(1L, nrow(spread)), , drop = FALSE]
        axis <- seed$along_axis
        proposals[[c("x", "y")[axis]]] <- proposals[[c("x", "y")[axis]]] +
          spread$along * (dimensions[2L] + strategy$padding / 25.4)
        proposals[[c("edge_x", "edge_y")[axis]]] <- proposals[[c("edge_x", "edge_y")[axis]]] +
          spread$along * (dimensions[2L] + strategy$padding / 25.4)
        radial <- c("x", "y")[3L-axis]
        proposals[[radial]] <- proposals[[radial]] + sign(seed[[radial]]) * spread$radial
        proposals[[paste0("edge_", radial)]] <- proposals[[paste0("edge_", radial)]] +
          sign(seed[[radial]]) * spread$radial
        slots <- rbind(proposals, slots)
      }
      if (region == "outside" && identical(strategy$arrangement, "auto")) {
        columns <- ggchord_label_slots(request, region, "columns", frame,
          resources$metrics, dimensions, resources$center_radius)
        columns$vjust <- .5; columns$arrangement <- "columns"
        columns$route_x <- columns$route_y <- NA_real_
        columns$edge_x <- columns$edge_y <- NA_real_
        columns$along_axis <- NA_integer_
        slots <- rbind(slots, columns)
      }
      arc_cache <- if (renderer == "arc") new.env(parent = emptyenv())
      best <- NULL
      feasible <- 0L
      prefer_radial <- region == "inside" && renderer == "arc" && request$leader == "auto"
      route_budget <- if (match(region, request$regions) < length(request$regions)) 8L else 24L
      for (j in seq_len(nrow(slots))) {
        slot <- slots[j, , drop = FALSE]
        if (anyNA(slot[c("x", "y", "just", "vjust", "arrangement")])) next
        if (region != "on_feature" && !identical(strategy$side, "both")) {
          displacement <- sum((c(slot$x, slot$y) - request$display) * request$normal)
          if ((strategy$side == "positive" && displacement < -1e-8) ||
              (strategy$side == "negative" && displacement > 1e-8)) next
        }
        if (region != "on_feature" && region != "fixed" &&
            abs(sum((c(slot$x, slot$y) - request$display) * request$normal)) + 1e-8 <
              strategy$offset / 25.4) next
        candidate <- ggchord_label_candidate(request, slot, orientation, renderer, fontface,
          resources$metrics, variant, dimensions, padding, arc_cache)
        if (identical(candidate$reason, "arc_self_overlap")) {
          reason <- candidate$reason
          if (region == "inside" && any(vapply(arc_cache$lines,
              function(m) m$total >= 2 * pi * frame$inner / min(resources$metrics), logical(1)))) break
          next
        }
        box <- candidate$box
        contained <- region %in% c("fixed", "on_feature") && length(own_polygons) &&
          ggchord_feature_contains_label(box, own_polygons, 1L)
        if (region == "on_feature" && !contained) {
          reason <- "owner_footprint"
          next
        }
        hard <- ggchord_label_hard_failure(request, box, region, frame, resources,
          exempt = if (contained) own else integer())
        if (!is.null(hard)) {
          reason <- hard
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
        candidate$arrangement <- slot$arrangement
        candidate$departure <- c(slot$route_x, slot$route_y)
        candidate$text_edge <- c(slot$edge_x, slot$edge_y)
        candidate$fit <- variant$fit
        candidate$contained <- contained
        candidate$rejected <- rejected
        candidate$conflicts <- unique(conflicts$request_id)
        if (!NROW(conflicts)) {
          if (candidate$contained || request$center || request$leader == "none" ||
              (region == "fixed" && request$leader == "auto")) return(candidate)
          prepared <- ggchord_label_resolved_geometry(request, candidate, layout, resources)
          route <- ggchord_annotation_segments(prepared$draw[
            prepared$draw$.component == "leader", , drop = FALSE], resources$metrics)
          crossing_route <- data.frame(x1 = route$x0, y1 = route$y0,
            x2 = route$x1, y2 = route$y1)
          crossings <- ggchord_external_route_crossing_count(crossing_route,
            as.matrix(resources$leaders %||% matrix(numeric(), ncol = 4L)))
          # Label-to-label clearance is a hard envelope. A leader's soft
          # crossing cost concerns actual text or its painted frame, not
          # the extra empty margin reserved between neighbouring words.
          through_text <- ggchord_inner_leader_hits(route, ggchord_label_route_boxes(occupied))
          through_route <- ggchord_inner_leader_hits(resources$leaders, ggchord_label_route_boxes(box))
          candidate$route <- route
          candidate$route_conflicts <- crossings + through_text + through_route
          lateral <- if (prefer_radial) ggchord_label_leader_lateral(route, request$normal) else 0
          candidate$route_cost <- 10 * (crossings + through_text + through_route) +
            sum(sqrt((route$x1-route$x0)^2 + (route$y1-route$y0)^2)) + 3 * lateral
          if (is.null(best) || candidate$route_cost < best$route_cost) best <- candidate
          feasible <- feasible + 1L
          if (!(crossings || through_text || through_route) && lateral < .01 / 25.4)
            return(candidate)
          if (feasible >= route_budget) break
          next
        }
        reason <- "text_collision"
        if (is.null(permitted_conflict) && request$allow_overlap &&
            all(conflicts$allow_overlap)) permitted_conflict <- candidate
      }
      if (!is.null(best)) {
        if (best$route_conflicts == 0L) return(best)
        region_route <- TRUE
        best$route_preference_cost <- best$route_cost + .5 * match(region, request$regions)
        if (is.null(routed_best) || best$route_preference_cost < routed_best$route_preference_cost)
          routed_best <- best
      }
    }
    rejected[region] <- if (region_route) "leader_conflict" else reason
  }
  # Crossing a word is a soft routing cost. Compare later permitted
  # regions before accepting that compromise, but keep the best legal
  # earlier placement when the declared fallback cannot improve it.
  if (!is.null(routed_best)) return(routed_best)
  if (!is.null(permitted_conflict)) return(permitted_conflict)
  reason <- tail(rejected, 1L)
  if (!identical(request$regions, "fixed") && !reason %in% c("no_owner_footprint", "wrap_limit"))
    reason <- "search_budget"
  list(rejected = rejected, reason = unname(reason))
}

ggchord_label_leader_route <- function(request, candidate, resources,
    attachment = request$display) {
  text <- c(candidate$row$x, candidate$row$y) / resources$metrics
  if (request$leader == "auto" && candidate$region == "inside" && request$kind == "feature") {
    direction <- request$normal * if (sum((text - attachment) * request$normal) < 0) -1 else 1
    boxes <- candidate$box
    glyphs <- candidate$row$.label_glyphs[[1L]]
    if (NROW(glyphs)) boxes <- boxes[nzchar(trimws(glyphs$text)), , drop = FALSE]
    corners <- ggchord_boxes_corners(boxes)
    if (nrow(corners)) {
      clearance <- .2 / 25.4
      reach <- max(sqrt(rowSums(sweep(corners, 2L, attachment)^2))) + clearance
      end <- attachment + direction * reach
      ray <- data.frame(x0 = attachment[1L], y0 = attachment[2L], x1 = end[1L], y1 = end[2L])
      hits <- ggchord_inner_leader_intervals(ray, boxes, shrink = 0)
      if (nrow(hits)) {
        distance <- max(0, min(hits$start) * reach - clearance)
        ray$x1 <- attachment[1L] + direction[1L] * distance
        ray$y1 <- attachment[2L] + direction[2L] * distance
        return(ray)
      }
    }
  }
  root <- data.frame(anchor_x = attachment[1L], anchor_y = attachment[2L],
    text_x = text[1L], text_y = text[2L])
  departure <- candidate$departure
  if (request$leader == "auto" && candidate$region == "outside" &&
      length(departure) == 2L && all(is.finite(departure))) {
    first <- data.frame(x0 = attachment[1L], y0 = attachment[2L],
      x1 = departure[1L], y1 = departure[2L])
    edge <- candidate$text_edge
    if (length(edge) == 2L && all(is.finite(edge))) return(rbind(first,
      data.frame(x0 = departure[1L], y0 = departure[2L], x1 = edge[1L], y1 = edge[2L])))
    root$anchor_x <- departure[1L]; root$anchor_y <- departure[2L]
    return(rbind(first, ggchord_domain_leader_route(root, candidate$box, 1, FALSE)))
  }
  ggchord_domain_leader_route(root, candidate$box, 1,
    request$leader == "elbow" || (request$leader == "auto" && candidate$arrangement == "columns"))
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
  line <- ggchord_label_leader_route(request, candidate, resources, attachment)
  if (!NROW(line)) return(list(draw = row, attachment = attachment * metrics))
  visible <- (line$x1 - line$x0)^2 + (line$y1 - line$y0)^2 > 1e-12
  line <- line[visible, , drop = FALSE]
  if (!nrow(line)) return(list(draw = row, attachment = attachment * metrics))
  leader <- row[rep(1L, nrow(line)), , drop = FALSE]
  leader$x <- line$x0 * metrics[1L]; leader$y <- line$y0 * metrics[2L]
  leader$xend <- line$x1 * metrics[1L]; leader$yend <- line$y1 * metrics[2L]
  leader$.component <- "leader"
  list(draw = rbind(row, leader), attachment = attachment * metrics)
}

# Reuse the circular sector optimiser on prepared candidates. Neighbours
# exchange measured radii while retaining their assigned region and style.
ggchord_label_refine_inner <- function(choices, requests, layout, resources) {
  if (!isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(choices)
  linked <- which(vapply(seq_along(choices), function(i) {
    candidate <- choices[[i]]
    identical(candidate$region, "inside") &&
      identical(candidate$row$.label_renderer, "arc") &&
      identical(requests[[i]]$leader, "auto") &&
      NROW(candidate$route) == 1L && !length(candidate$conflicts)
  }, logical(1)))
  if (length(linked) < 3L) return(choices)
  metrics <- resources$metrics
  resources$static_boxes <- ggchord_rbind_fill(list(resources$static_boxes,
    resources$center_boxes)) %||% ggchord_text_boxes(data.frame())
  labels <- lapply(choices[linked], function(x) c(x$row$x, x$row$y) / metrics)
  names(labels) <- linked
  anchors <- vapply(requests[linked], function(r)
    atan2(r$display[2L], r$display[1L]), numeric(1))
  names(anchors) <- linked
  angular_width <- vapply(linked, function(i) {
    xy <- labels[[as.character(i)]]
    corners <- ggchord_boxes_corners(choices[[i]]$box)
    angle <- atan2(corners[, 2L], corners[, 1L]) - atan2(xy[2L], xy[1L])
    max(abs(atan2(sin(angle), cos(angle)))) +
      1 / (25.4 * max(sqrt(sum(xy^2)), 1e-8))
  }, numeric(1))
  grouping <- vapply(requests[linked], function(r)
    paste(r$row$accver, r$priority, sep = "/"), character(1))
  groups <- lapply(split(seq_along(linked), grouping), function(group) {
    if (length(group) < 3L) return(NULL)
    sectors <- ggchord_circular_callout_groups(anchors[group], angular_width[group])
    lapply(sectors[lengths(sectors) >= 3L], function(sector) linked[group[sector]])
  })
  for (group in unlist(groups, recursive = FALSE)) {
    xy <- labels[as.character(group)]
    radii <- vapply(xy, function(point) sqrt(sum(point^2)), numeric(1))
    tracks <- sort(radii, decreasing = TRUE)
    tracks <- tracks[c(TRUE, -diff(tracks) > 1 / 25.4)]
    if (length(tracks) < 2L) next
    others <- choices[setdiff(seq_along(choices), group)]
    occupied <- ggchord_rbind_fill(lapply(others, `[[`, "box")) %||%
      ggchord_text_boxes(data.frame())
    paint <- ggchord_label_route_boxes(occupied)
    leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% resources$leaders
    angles <- unname(anchors[as.character(group)])
    options <- lapply(seq_along(group), function(j) {
      i <- group[j]
      original <- choices[[i]]
      request <- requests[[i]]
      original_xy <- xy[[j]]
      described <- function(candidate) {
        row <- candidate$row
        row$x <- row$x / metrics[1L]; row$y <- row$y / metrics[2L]
        descriptor <- ggchord_circular_callout_choice(row, candidate$box,
          candidate$route, angles[j], 1 / 25.4)
        descriptor$track <- which.min(abs(descriptor$radius - tracks))
        descriptor$cost <- descriptor$cost + 6 * (
          ggchord_inner_leader_hits(candidate$route, paint) +
          ggchord_inner_leader_hits(leaders, ggchord_label_route_boxes(candidate$box)))
        descriptor$candidate <- candidate
        descriptor
      }
      initial <- described(original)
      radius <- sqrt(sum(request$display^2))
      delta <- tracks - radius
      offset <- request$strategy$offset / 25.4
      depth <- ggchord_label_inner_depth(request, radius)
      side <- switch(request$strategy$side,
        positive = delta >= 0, negative = delta <= 0, both = rep(TRUE, length(delta)))
      allowed <- abs(delta) >= offset - 1e-8 & side & (delta >= 0 | -delta <= depth)
      width <- angular_width[match(i, linked)]
      offsets <- unique(c(c(0, -.33, .33, -.67, .67) * width, initial$angle))
      positions <- expand.grid(radius = tracks[allowed], angle = angles[j] + offsets)
      frame <- ggchord_label_region_frame(request, layout, metrics)
      variant <- data.frame(label = original$row$label, size = original$row$size)
      cache <- new.env(parent = emptyenv())
      proposals <- lapply(seq_len(nrow(positions)), function(k) {
        slot <- data.frame(x = positions$radius[k] * cos(positions$angle[k]),
          y = positions$radius[k] * sin(positions$angle[k]), just = .5, vjust = .5)
        point <- c(slot$x, slot$y)
        displacement <- sum((point - request$display) * request$normal)
        if (sum((point - original_xy)^2) < 1e-12 ||
            abs(displacement) + 1e-8 < offset ||
            (request$strategy$side == "positive" && displacement < -1e-8) ||
            (request$strategy$side == "negative" && displacement > 1e-8)) return(NULL)
        candidate <- ggchord_label_candidate(request, slot, "tangent", "arc",
          original$row$fontface, metrics, variant, c(0, 0),
          request$strategy$padding / (2 * 25.4), cache)
        box <- candidate$box
        if (!NROW(box) ||
            !is.null(ggchord_label_hard_failure(request, box, "inside", frame, resources)) ||
            ggchord_boxes_overlap_any(box, occupied)) return(NULL)
        original_fields <- setdiff(names(original), names(candidate))
        candidate[original_fields] <- original[original_fields]
        geometry <- ggchord_label_resolved_geometry(request, candidate, layout, resources)$draw
        route <- ggchord_annotation_segments(geometry[geometry$.component %in% "leader",
          , drop = FALSE], metrics)
        if (NROW(route) != 1L || ggchord_inner_leaders_cross(route, leaders))
          return(NULL)
        lateral <- ggchord_label_leader_lateral(route, request$normal)
        if (lateral >= .01 / 25.4) return(NULL)
        candidate$route <- route
        candidate$route_conflicts <- as.integer(ggchord_inner_leader_hits(route, paint)) +
          as.integer(ggchord_inner_leader_hits(leaders, ggchord_label_route_boxes(box)))
        candidate$route_cost <- 10 * candidate$route_conflicts +
          sum(sqrt((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2))
        described(candidate)
      })
      c(list(initial), Filter(Negate(is.null), proposals))
    })
    improved <- ggchord_choose_circular_callouts(options, angles)
    if (is.null(improved)) next
    original <- choices[group]
    revised <- Map(function(options, index) options[[index]]$candidate, options, improved)
    blocked <- function(candidates) {
      boxes <- lapply(candidates, function(candidate) ggchord_label_route_boxes(candidate$box))
      sum(vapply(seq_along(candidates), function(i) {
        others <- ggchord_rbind_fill(c(list(paint), boxes[-i]))
        ggchord_inner_leader_hits(candidates[[i]]$route, others) +
          ggchord_inner_leader_hits(leaders, boxes[[i]])
      }, integer(1)))
    }
    if (blocked(revised) <= blocked(original)) choices[group] <- revised
  }
  choices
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
  reference <- vapply(requests, function(r) r$row$accver, character(1))
  source_position <- vapply(requests, function(r) r$row$anchor_position, numeric(1))
  order <- order(!center, -priority, freedom, enc2utf8(reference), source_position,
    enc2utf8(ids), method = "radix")
  metrics <- ggchord_annotation_metric(layout) * 25.4
  resources <- ggchord_label_hard_resources(plot, layout, metrics)
  reserves <- ggchord_label_center_resources(plot, layout)
  resources$center_circle <- reserves$circle_mm
  resources$center_radius <- reserves$radius_mm
  resources$center_boxes <- reserves$boxes
  if (isTRUE(layout$circular) && any(vapply(requests, function(r)
      "inside" %in% r$regions, logical(1)))) {
    resources$inner_tracks <- ggchord_label_inner_tracks(layout, resources)
    resources$inner_neighbours <- ggchord_label_inner_neighbours(requests, order)
  }
  resources$outer_seeds <- ggchord_label_outer_seeds(requests, layout, resources)
  resources$leaders <- data.frame(x0 = numeric(), y0 = numeric(), x1 = numeric(), y1 = numeric())
  solve <- function(sequence) {
    fixed <- resources
    occupied <- ggchord_text_boxes(data.frame())
    chosen <- vector("list", length(requests))
    for (i in sequence) {
      request <- requests[[i]]
      candidate <- ggchord_label_pick(request, layout, fixed, occupied)
      if (is.null(candidate$row) && "inside" %in% request$regions &&
          is.finite(ggchord_label_inner_depth(request, sqrt(sum(request$display^2))))) {
        request$allow_deep_inside <- TRUE
        candidate <- ggchord_label_pick(request, layout, fixed, occupied)
      }
      chosen[[i]] <- candidate
      if (NROW(candidate$route)) fixed$leaders <- rbind(fixed$leaders, candidate$route)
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
  outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
  if (length(outside) && any(vapply(requests[outside], function(r)
      r$regions[1L] != "outside", logical(1)))) {
    proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
    resources$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
    choices <- solve(order)
  }
  choices <- ggchord_label_refine_inner(choices, requests, layout, resources)
  refine_again <- FALSE
  # A few inner words may have legal footprints but blocked exit routes.
  # Compare their declared outside alternatives jointly with the existing
  # perimeter, rather than fitting each into that queue's leftover space.
  movable <- vapply(seq_along(requests), function(i)
    identical(choices[[i]]$region, "inside") && "outside" %in% requests[[i]]$regions, logical(1))
  paint <- lapply(choices, function(x) ggchord_label_route_boxes(x$box))
  reroute <- integer()
  for (i in seq_along(choices)) if (NROW(choices[[i]]$route)) {
    blocked <- which(vapply(seq_along(choices), function(j)
      i != j && NROW(paint[[j]]) > 0L &&
        ggchord_inner_leader_hits(choices[[i]]$route, paint[[j]]), logical(1)))
    for (j in blocked) {
      alternatives <- c(i, j)[movable[c(i, j)]]
      if (!length(alternatives)) next
      # Preserve a small local name when a larger word blocks its route.
      # Explicit request priority takes precedence over measured word size.
      priority <- vapply(requests[alternatives], `[[`, numeric(1), "priority")
      width <- vapply(paint[alternatives], function(box) sum(box$w), numeric(1))
      preferred <- order(priority, -width, enc2utf8(ids[alternatives]), method = "radix")[1L]
      reroute <- union(reroute, alternatives[preferred])
    }
  }
  if (length(reroute)) {
    original <- requests
    original_seeds <- resources$outer_seeds
    route_score <- function(selected) {
      legal <- !vapply(selected, function(x) is.null(x$row), logical(1))
      region <- vapply(which(legal), function(i)
        match(selected[[i]]$region, original[[i]]$regions), integer(1))
      boxes <- ggchord_rbind_fill(lapply(which(legal), function(i) {
        b <- ggchord_label_route_boxes(selected[[i]]$box)
        b$.route_owner <- i
        b
      }))
      lines <- ggchord_rbind_fill(lapply(which(legal), function(i) {
        d <- selected[[i]]$route
        if (!NROW(d)) return(NULL)
        d$.route_owner <- i
        d
      }))
      blocked <- if (NROW(lines)) sum(vapply(split(lines, lines$.route_owner), function(d)
        ggchord_inner_leader_hits(d, boxes[boxes$.route_owner != d$.route_owner[1L], , drop = FALSE]),
        logical(1))) else 0L
      crossing <- if (NROW(lines)) nrow(ggchord_crossing_leader_pairs(data.frame(
        x1 = lines$x0, y1 = lines$y0, x2 = lines$x1, y2 = lines$y1), lines$.route_owner)) else 0L
      c(sum(legal), -blocked, -crossing, -sum(region),
        -sum(vapply(selected, function(x) x$route_cost %||% 0, numeric(1))))
    }
    before <- route_score(choices)
    for (i in reroute) requests[[i]]$regions <- "outside"
    outside <- union(reroute, which(vapply(choices, function(x)
      identical(x$region, "outside"), logical(1))))
    proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
    resources$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
    trial <- solve(order)
    after <- route_score(trial)
    changed <- which(after != before)[1L]
    if (!is.na(changed) && after[changed] > before[changed]) {
      for (i in reroute) if (!is.null(trial[[i]]$row)) {
        trial[[i]]$rejected <- choices[[i]]$rejected
        trial[[i]]$rejected["inside"] <- "leader_conflict"
      }
      choices <- trial
      refine_again <- TRUE
    } else resources$outer_seeds <- original_seeds
    requests <- original
  }
  unplaced <- which(vapply(choices, function(x) is.null(x$row), logical(1)))
  # Retry blocked requests within their priority group. Perimeter reflow
  # and routing costs above already handle fully placed annotations.
  # Higher priority and required content retain precedence in every arrangement.
  utility <- function(choices) {
    legal <- !vapply(choices, function(x) is.null(x$row), logical(1))
    rank <- vapply(which(legal), function(i)
      match(choices[[i]]$region, requests[[i]]$regions), integer(1))
    route <- vapply(choices, function(x) x$route_cost %||% 0, numeric(1))
    c(sum(legal), -sum(rank), -sum(lengths(lapply(choices, `[[`, "conflicts"))), -sum(route))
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
      refine_again <- TRUE
    }
  }
  if (refine_again) choices <- ggchord_label_refine_inner(choices, requests, layout, resources)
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
    record$selected_arrangement <- if (is.na(region)) NA_character_ else selected$arrangement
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
  if (isTRUE(layout$circular))
    layout$layer_geometry <- ggchord_detour_crossing_leaders(layout$layer_geometry, layout)
  layout$layer_geometry <- ggchord_mark_leader_crossings(layout$layer_geometry, layout)
  layout$annotation_positions$leader_route_status <- NA_character_
  for (id in names(groups)) {
    data <- layout$layer_geometry[[id]]$domain_label
    if ("leader_route_status" %in% names(data)) {
      text <- data[data$.component == "text", , drop = FALSE]
      at <- match(layout$annotation_positions$request_id, text$request_id)
      keep <- !is.na(at)
      layout$annotation_positions$leader_route_status[keep] <- text$leader_route_status[at[keep]]
    }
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
    paste(strtrim(head(positions$request_id[failed], 3L), 96L), collapse = ", "),
    ". Increase the canvas, allow another fallback region, or select fewer labels.")
  if (policy$on_failure == "error") ggchord_abort(message,
    class = "ggchord_annotation_error", positions = positions, call = NULL)
  warning(message, call. = FALSE)
  invisible(NULL)
}
