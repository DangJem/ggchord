# Site symbols may move while their source anchors and cut contacts stay fixed.
# Projection is applied to the measured marks before any symbol allocation.
ggchord_project_position_points <- function(xy, reference, layout) {
  # These are already prepared vertices, not a table of drawing components.
  # Use the same path transforms without eight pair-column searches and
  # data-frame construction for every contour in the collision solver.
  ids <- rep_len(as.character(reference), nrow(xy))
  if (isTRUE(layout$curved_backbone)) {
    ref <- layout$sequence_reference
    at <- which(ids %in% names(ref$curvature) & is.finite(xy[, 1L]))
    xy[at, 2L] <- xy[at, 2L] + ggchord_backbone_bend(xy[at, 1L], ids[at], ref)
  }
  if (isTRUE(layout$radial_projected))
    xy <- ggchord_radial_points(xy[, 1L], xy[, 2L], ids, layout$radial_frames)
  if (isTRUE(layout$sankey_projected))
    xy <- ggchord_sankey_points(xy[, 1L], xy[, 2L], ids, layout$sankey_frames)
  if (isTRUE(layout$vertical_projected)) xy <- xy[, c(2L, 1L), drop = FALSE]
  colnames(xy) <- c("x", "y")
  xy
}

ggchord_site_symbol_direction <- function(pos, id, layout, direction, units) {
  length <- layout$sequence_reference$lens[[id]]
  step <- max(length * 1e-5, 1e-3)
  local <- ggchord_track_frame(c(max(0, pos - step), min(length, pos + step)),
    id, layout)$base
  if (direction == "normal") {
    frame <- ggchord_track_frame(pos, id, layout)
    local <- rbind(local, frame$base, frame$base + frame$normal)
  }
  xy <- ggchord_project_position_points(local, id, layout)
  displacement <- (xy[2L, ] - xy[1L, ]) / units
  if (direction == "normal") {
    perpendicular <- c(-displacement[2L], displacement[1L])
    outward <- (xy[4L, ] - xy[3L, ]) / units
    displacement <- if (sum(perpendicular * outward) >= 0) perpendicular else -perpendicular
  }
  length <- sqrt(sum(displacement^2))
  if (!is.finite(length) || length <= 1e-10)
    ggchord_stop("Site symbol has an undefined local ", direction, " on reference '", id, "'")
  unname(displacement / length)
}

ggchord_site_symbol_boxes <- function(data, layer, units) {
  p <- layer$aes_params
  linewidth <- p$linewidth %||% .4
  stroke <- p$stroke %||% .4
  do.call(rbind, lapply(split(seq_len(nrow(data)), data$group), function(rows) {
    d <- data[rows, , drop = FALSE]
    part <- d$.component[1L]
    outset <- switch(part,
      point = (d$.block_size[1L] + stroke) / 2,
      diamond = (d$.block_size[1L] + stroke) / 2,
      block = (d$.block_size[1L] + linewidth) / 2,
      linewidth / 2)
    # Mapped dimensions may vary across a layer. Use the greatest applicable
    # fixed stroke here; each symbol size has already been prepared.
    outset <- max(outset)
    c(xmin = min(d$x) / units[1L] - outset, xmax = max(d$x) / units[1L] + outset,
      ymin = min(d$y) / units[2L] - outset, ymax = max(d$y) / units[2L] + outset)
  }))
}

ggchord_site_box_polygon <- function(box) {
  data.frame(x = box[c(1L, 2L, 2L, 1L)], y = box[c(3L, 3L, 4L, 4L)],
    row.names = NULL)
}

ggchord_site_symbol_candidates <- function(limit, side) {
  if (limit == 0) return(0)
  distances <- seq(0, limit, length.out = max(2L, min(201L, ceiling(limit / .10) + 1L)))
  switch(side, positive = distances, negative = -distances,
    both = c(0, as.vector(rbind(distances[-1L], -distances[-1L]))))
}

ggchord_site_box_hits <- function(box, rectangles, polygons, bounds) {
  if (nrow(rectangles) && any(box[1L] < rectangles[, 2L] & box[2L] > rectangles[, 1L] &
      box[3L] < rectangles[, 4L] & box[4L] > rectangles[, 3L])) return(TRUE)
  if (!length(polygons)) return(FALSE)
  relevant <- which(box[1L] < bounds[, 2L] & box[2L] > bounds[, 1L] &
    box[3L] < bounds[, 4L] & box[4L] > bounds[, 3L])
  if (!length(relevant)) return(FALSE)
  candidate <- ggchord_site_box_polygon(box)
  any(vapply(polygons[relevant], ggchord_track_polygons_overlap, logical(1), a = candidate))
}

ggchord_site_body_record <- function(layer, geometry, input, row, id, identity,
                                    refs, strategy, normal, tangent) {
  reference <- refs$source
  instance <- refs$instance
  entity <- identity$id
  if (is.na(entity) || identity$ambiguous) entity <- identity$key
  fields <- intersect(c("pos", "boundary", "boundary2", "cut_top", "cut_bottom"), names(input))
  source <- lapply(fields, function(name) {
    original <- input[[paste0(".source_", name)]] %||% input[[paste0(".window_source_", name)]]
    if (!is.null(original)) return(original[row])
    value <- input[[name]][row]
    at <- match(id, layer$display_instances$key)
    from <- layer$display_instances$window_start[at] %||% 1
    value + from - 1
  })
  names(source) <- fields
  source$seq_id <- reference
  data.frame(owner_layer = layer$id, entity_id = entity,
    placement_unit_id = ggchord_annotation_key(layer$id, instance, identity$key),
    reference_id = reference, display_instance = instance,
    declared_position = if (isTRUE(layer$position_explicit)) strategy else NA_character_,
    resolved_position = strategy, default_origin = if (isTRUE(layer$position_explicit)) "explicit" else "identity",
    body_region = "backbone", normal_offset_mm = normal, tangent_offset_mm = tangent,
    status = "placed", source_members = I(list(input$source_members[[row]] %||% identity$source_row)),
    source_anchor = I(list(source)),
    display_anchor = I(list(c(x = geometry$anchor_x[1L], y = geometry$anchor_y[1L]))),
    symbol_position = I(list(if (layer$annotation_location == "site") c(x = geometry$x0[1L],
      y = geometry$y0[1L]))), stringsAsFactors = FALSE)
}

ggchord_position_site_symbols <- function(layout, plot) {
  positions <- list()
  requests <- list()
  fixed <- list()
  units <- unname(ggchord_annotation_metric(layout))
  owners <- names(layout$layer_geometry)
  for (layer in plot$layers) {
    owner <- layer$ggchord_layer_id
    if (is.null(owner) || !owner %in% owners) next
    data <- layout$layer_geometry[[owner]]$restriction_site
    if (!NROW(data)) next
    input <- layout$layer_inputs[[owner]]$restriction_site
    p <- layer$ggchord_params
    position <- p$feature_position
    strategy <- position$strategy %||% "identity"
    identity <- ggchord_annotation_identity(input, p$annotation_location)
    refs <- ggchord_position_references(layout, as.character(input$seq_id))
    p$id <- owner
    p$display_instances <- layout$display_instances
    if (strategy == "site_spread") {
      limits <- ggchord_position_values(position, "max_displacement", input, layout)
      padding <- ggchord_position_values(position, "padding", input, layout)
    }
    for (vertices in split(seq_len(nrow(data)), data$source_row)) {
      mark <- data[vertices, , drop = FALSE]
      row <- mark$source_row[1L]
      id <- input$seq_id[row]
      params <- list(data = mark, rows = vertices, row = row, id = id, p = p, strategy = strategy,
        input = input, identity = identity[row, , drop = FALSE],
        refs = list(source = refs$source[row], instance = refs$instance[row]),
        boxes = ggchord_site_symbol_boxes(mark, layer, units))
      if (strategy == "site_spread") {
        params$limit <- limits[row]
        params$padding <- padding[row]
        priority <- input$position_priority[row] %||% 0
        params$priority <- if (position$settings$order != "priority" || is.na(priority)) 0 else priority
        requests[[length(requests) + 1L]] <- params
      } else {
        fixed[[length(fixed) + 1L]] <- params
      }
    }
  }
  if (!length(requests) && !length(fixed)) return(layout)
  footprints <- list()
  register <- function(request, geometry, boxes, displacement) {
    i <- length(positions) + 1L
    normal <- geometry$.position_offset_mm[1L]
    direction <- request$p$feature_position$settings$direction
    tangent <- if (identical(direction, "tangent")) displacement else 0
    if (identical(direction, "normal")) normal <- displacement
    positions[[i]] <<- ggchord_site_body_record(request$p, geometry, request$input,
      request$row, request$id, request$identity, request$refs, request$strategy, normal, tangent)
    footprints[[i]] <<- lapply(seq_len(nrow(boxes)), function(j) {
      polygon <- ggchord_site_box_polygon(boxes[j, ])
      polygon$x <- polygon$x * units[1L]
      polygon$y <- polygon$y * units[2L]
      polygon$.label_polygon_owner <- request$p$id
      polygon$source_row <- request$row
      polygon
    })
  }
  occupied <- matrix(numeric(), ncol = 4L)
  for (request in fixed) {
    occupied <- rbind(occupied, request$boxes)
    register(request, request$data, request$boxes, 0)
  }
  if (length(requests)) {
    policies <- lapply(requests, function(x) x$p$feature_position$settings)
    scopes <- vapply(policies, function(x) x$collision_scope %||% "", character(1))
    for (scope in setdiff(unique(scopes), "")) {
      if (length(unique(policies[scopes == scope])) > 1L)
        ggchord_stop("Incompatible Site symbol policies in collision_scope '", scope, "'")
    }
    polygons <- ggchord_annotation_polygons(layout$layer_geometry, units)
    polygons <- c(polygons, lapply(layout$track_band_polygons, function(p) {
      p$x <- p$x / units[1L]; p$y <- p$y / units[2L]
      p
    }))
    bounds <- if (length(polygons)) t(vapply(polygons, function(p)
      c(range(p$x), range(p$y)), numeric(4))) else matrix(numeric(), ncol = 4L)
    limits <- c(plot$coordinates$user_xlim %||% c(-Inf, Inf),
      plot$coordinates$user_ylim %||% c(-Inf, Inf)) / rep(units, each = 2L)
    order <- order(
      -vapply(requests, `[[`, numeric(1), "priority"),
      vapply(requests, function(x) x$refs$source, character(1)),
      vapply(requests, function(x) (x$input$.site_edge %||% x$input$pos)[x$row], numeric(1)),
      vapply(requests, function(x) x$identity$key, character(1)),
      vapply(requests, function(x) x$p$id, character(1)), method = "radix")
    for (request in requests[order]) {
      geometry <- request$data
      owner <- request$p$id
      direction <- request$p$feature_position$settings$direction
      side <- request$p$feature_position$settings$side
      is_cont <- ggchord_is_continuous_unit(layout$seq_unit %||% layout$sequence_reference$seq_unit)
      vector <- ggchord_site_symbol_direction((request$input$.site_edge %||% ggchord_residue_center(request$input$pos, continuous = is_cont))[request$row], request$id,
        layout, direction, units)
      margin <- request$padding * c(-1, 1, -1, 1)
      clear <- function(distance) {
        delta <- rep(distance * vector, each = 2L)
        boxes <- sweep(request$boxes, 2L, delta + margin, "+")
        if (any(boxes[, 1L] < limits[1L] | boxes[, 2L] > limits[2L] |
          boxes[, 3L] < limits[3L] | boxes[, 4L] > limits[4L])) return(FALSE)
        !any(vapply(seq_len(nrow(boxes)), function(i)
          ggchord_site_box_hits(boxes[i, ], occupied, polygons, bounds), logical(1)))
      }
      distance <- NA_real_
      for (candidate in ggchord_site_symbol_candidates(request$limit, side)) {
        if (!clear(candidate)) next
        distance <- candidate
        break
      }
      if (is.na(distance)) {
        entity <- request$identity$id
        if (is.na(entity)) entity <- request$identity$key
        ggchord_stop("Site layer '", owner, "', entity '", entity,
          "': no legal symbol position found within ", request$limit,
          " mm using position_spread()")
      }
      shift <- distance * vector * units
      geometry$x <- geometry$x + shift[1L]
      geometry$y <- geometry$y + shift[2L]
      geometry$x0 <- geometry$x0 + shift[1L]
      geometry$y0 <- geometry$y0 + shift[2L]
      boxes <- sweep(request$boxes, 2L, rep(distance * vector, each = 2L), "+")
      occupied <- rbind(occupied, sweep(boxes, 2L, margin, "+"))
      register(request, geometry, boxes, distance)
      layer_data <- layout$layer_geometry[[owner]]$restriction_site
      layer_data[request$rows, ] <- geometry
      if (distance != 0) {
        stem <- geometry[rep(1L, 2L), , drop = FALSE]
        stem$group <- max(layer_data$group) + 1L
        stem$x <- c(stem$anchor_x[1L], stem$x0[1L])
        stem$y <- c(stem$anchor_y[1L], stem$y0[1L])
        stem$.component <- "path"
        stem$.shape_part <- "body"
        stem$.block_size <- 0
        layer_data <- rbind(layer_data, stem)
      }
      layout$layer_geometry[[owner]]$restriction_site <- layer_data
    }
    for (idx in seq_len(2L)) {
      axis <- c("x", "y")[idx]
      limits <- range(occupied[, c(2L * idx - 1L, 2L * idx)]) * units[idx]
      minimum <- paste0(axis, "_min")
      maximum <- paste0(axis, "_max")
      layout$extremes[[minimum]] <- min(layout$extremes[[minimum]], limits[1L])
      layout$extremes[[maximum]] <- max(layout$extremes[[maximum]], limits[2L])
    }
  }
  layout$site_footprints <- unlist(footprints, recursive = FALSE)
  layout$body_positions <- ggchord_rbind_fill(c(list(layout$body_positions), positions))
  layout
}
