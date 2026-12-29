ggchord_route_inflate <- function(boxes, padding) {
  for (name in intersect(c("xmin", "ymin"), names(boxes))) boxes[[name]] <- boxes[[name]]-padding
  for (name in intersect(c("xmax", "ymax"), names(boxes))) boxes[[name]] <- boxes[[name]]+padding
  boxes
}

# Deterministic physical routes. These adjust drawing, never source intervals.
ggchord_route_segment_hits <- function(a, b, boxes, tolerance = 1e-7) {
  if (!nrow(boxes)) return(logical())
  enter <- rep(0, nrow(boxes)); leave <- rep(1, nrow(boxes))
  for (axis in 1:2) {
    lo <- boxes[[if (axis == 1L) 'xmin' else 'ymin']] + tolerance
    hi <- boxes[[if (axis == 1L) 'xmax' else 'ymax']] - tolerance
    delta <- b[axis] - a[axis]
    if (abs(delta) < 1e-12) {
      leave[a[axis] <= lo | a[axis] >= hi] <- -Inf
    } else {
      first <- (lo - a[axis])/delta; last <- (hi - a[axis])/delta
      enter <- pmax(enter, pmin(first, last)); leave <- pmin(leave, pmax(first, last))
    }
  }
  enter < leave & leave > 0 & enter < 1
}

# Same proper-interior test as annotation leaders, vectorized over barriers.
ggchord_route_segment_crossings <- function(a, b, barriers, tolerance = 1e-9) {
  if (is.null(barriers) || !nrow(barriers)) return(logical())
  rx <- b[1]-a[1]; ry <- b[2]-a[2]
  sx <- barriers$x2-barriers$x1; sy <- barriers$y2-barriers$y1
  denominator <- rx*sy-ry*sx
  valid <- is.finite(denominator) & abs(denominator) > tolerance
  out <- rep(FALSE, nrow(barriers))
  qx <- barriers$x1[valid]-a[1]; qy <- barriers$y1[valid]-a[2]
  t <- (qx*sy[valid]-qy*sx[valid])/denominator[valid]
  u <- (qx*ry-qy*rx)/denominator[valid]
  out[valid] <- t > tolerance & t < 1-tolerance & u > tolerance & u < 1-tolerance
  out
}

# Batch the existing strict rectangle/segment decisions for graph neighbours.
ggchord_route_targets_blocked <- function(a, targets, boxes, barriers, tolerance = 1e-7) {
  n <- nrow(targets)
  if (!n) return(logical())
  obstacles <- NROW(boxes) + NROW(barriers)
  if (as.double(n) * obstacles > 65536) {
    # The exact clipping test operates on bounded batches. All segments in
    # a batch lie inside the envelope of the root and its target endpoints.
    # Restrict the matrix columns to obstacles that can touch that envelope.
    size <- max(1L, floor(65536 / obstacles))
    result <- logical(n)
    for (first in seq.int(1L, n, by = size)) {
      rows <- seq.int(first, min(n, first + size - 1L))
      local <- targets[rows, , drop = FALSE]
      xr <- range(a[1L], local[, 1L]); yr <- range(a[2L], local[, 2L])
      bx <- if (NROW(boxes)) boxes[which(boxes$xmin <= xr[2L] + tolerance &
        boxes$xmax >= xr[1L] - tolerance & boxes$ymin <= yr[2L] + tolerance &
        boxes$ymax >= yr[1L] - tolerance), , drop = FALSE] else boxes
      lines <- if (NROW(barriers)) barriers[which(pmin(barriers$x1, barriers$x2) <= xr[2L] + tolerance &
        pmax(barriers$x1, barriers$x2) >= xr[1L] - tolerance &
        pmin(barriers$y1, barriers$y2) <= yr[2L] + tolerance &
        pmax(barriers$y1, barriers$y2) >= yr[1L] - tolerance), , drop = FALSE] else barriers
      # A single target never needs a large neighbour matrix: use the same
      # scalar clipping and proper-interior barrier tests.
      if (length(rows) == 1L) result[rows] <- any(ggchord_route_segment_hits(a, local[1L, ], bx, tolerance)) ||
        any(ggchord_route_segment_crossings(a, local[1L, ], lines)) else
        result[rows] <- ggchord_route_targets_blocked(a, local, bx, lines, tolerance)
    }
    return(result)
  }
  result <- rep(FALSE, n)
  if (nrow(boxes)) {
    enter <- matrix(0, n, nrow(boxes)); leave <- matrix(1, n, nrow(boxes))
    for (axis in 1:2) {
      lo <- boxes[[if (axis == 1L) 'xmin' else 'ymin']] + tolerance
      hi <- boxes[[if (axis == 1L) 'xmax' else 'ymax']] - tolerance
      delta <- targets[, axis]-a[axis]
      moving <- abs(delta) >= 1e-12
      if (any(moving)) {
        first <- outer(rep(1, sum(moving)), lo-a[axis])/delta[moving]
        last <- outer(rep(1, sum(moving)), hi-a[axis])/delta[moving]
        enter[moving, ] <- pmax(enter[moving, , drop = FALSE], pmin(first, last))
        leave[moving, ] <- pmin(leave[moving, , drop = FALSE], pmax(first, last))
      }
      outside <- a[axis] <= lo | a[axis] >= hi
      if (any(!moving) && any(outside)) leave[!moving, outside] <- -Inf
    }
    result <- rowSums(enter < leave & leave > 0 & enter < 1) > 0
  }
  if (!is.null(barriers) && nrow(barriers)) {
    rx <- targets[, 1]-a[1]; ry <- targets[, 2]-a[2]
    sx <- barriers$x2-barriers$x1; sy <- barriers$y2-barriers$y1
    denominator <- outer(rx, sy)-outer(ry, sx)
    valid <- is.finite(denominator) & abs(denominator) > 1e-9
    qx <- barriers$x1-a[1]; qy <- barriers$y1-a[2]
    t <- matrix(rep(qx*sy-qy*sx, each = n), n)/denominator
    u <- (outer(ry, qx)-outer(rx, qy))/denominator
    result <- result | rowSums(valid & t > 1e-9 & t < 1-1e-9 & u > 1e-9 & u < 1-1e-9,
      na.rm = TRUE) > 0
  }
  unname(result)
}

ggchord_route_shortest <- function(start, end, boxes, canvas, clearance = .6, barriers = NULL) {
  if (any(c(start, end) < 0) || any(c(start[1], end[1]) > canvas[1]) ||
      any(c(start[2], end[2]) > canvas[2])) return(NULL)
  padded <- ggchord_route_inflate(boxes, clearance)
  # Fixed endpoints inside a padded obstacle cannot reach an exterior route.
  # Reject that case before constructing its visibility graph.
  if (any(ggchord_route_segment_hits(start, start, padded)) ||
      any(ggchord_route_segment_hits(end, end, padded))) return(NULL)
  crosses <- function(a, b) {
    any(ggchord_route_segment_crossings(a, b, barriers))
  }
  if (!any(ggchord_route_segment_hits(start, end, padded)) && !crosses(start, end)) return(rbind(start, end))
  corners <- do.call(rbind, lapply(seq_len(nrow(padded)), function(i)
    as.matrix(expand.grid(x = c(padded$xmin[i], padded$xmax[i]),
      y = c(padded$ymin[i], padded$ymax[i])))))
  if (!is.null(barriers) && nrow(barriers)) {
    endpoints <- rbind(as.matrix(barriers[c('x1', 'y1')]), as.matrix(barriers[c('x2', 'y2')]))
    near <- do.call(rbind, lapply(seq_len(nrow(endpoints)), function(i)
      sweep(as.matrix(expand.grid(x = c(-1, 1)*clearance,
        y = c(-1, 1)*clearance)), 2, endpoints[i, ], '+')))
    corners <- rbind(corners, near)
  }
  corners <- corners[corners[, 1] >= clearance & corners[, 1] <= canvas[1] - clearance &
    corners[, 2] >= clearance & corners[, 2] <= canvas[2] - clearance, , drop = FALSE]
  nodes <- unique(rbind(start, end, corners))
  remaining <- sqrt(rowSums(sweep(nodes, 2L, end, "-")^2))
  # Any continuation is at least the straight distance to the destination.
  # A roundoff allowance protects tied routes and the original stable order.
  slack <- 64 * .Machine$double.eps * max(1, abs(nodes)) * nrow(nodes)
  distance <- rep(Inf, nrow(nodes)); distance[1L] <- 0
  previous <- rep(NA_integer_, nrow(nodes)); visited <- rep(FALSE, nrow(nodes))
  for (step in seq_len(nrow(nodes))) {
    available <- which(!visited)
    at <- available[which.min(distance[available])]
    if (!is.finite(distance[at])) return(NULL)
    if (at == 2L) break
    visited[at] <- TRUE
    to <- which(!visited)
    costs <- sqrt(rowSums(sweep(nodes[to, , drop = FALSE], 2, nodes[at, ], '-')^2))
    improved <- distance[at]+costs < distance[to]
    if (is.finite(distance[2L]))
      improved <- improved & distance[at] + costs + remaining[to] <= distance[2L] + slack
    to <- to[improved]; costs <- costs[improved]
    if (length(to)) {
      clear <- !ggchord_route_targets_blocked(nodes[at, ],
        nodes[to, , drop = FALSE], padded, barriers)
      distance[to[clear]] <- distance[at]+costs[clear]
      previous[to[clear]] <- at
    }
  }
  if (!is.finite(distance[2L])) return(NULL)
  route <- 2L
  while (route[1L] != 1L) route <- c(previous[route[1L]], route)
  nodes[route, , drop = FALSE]
}

# Device metrics of final native layer text. Rectangles conservatively enclose
# rotated glyphs; arc strings receive a larger envelope, not an exact-glyph claim.
ggchord_fusion_text_obstacles <- function(panel, id) {
  coordinate <- panel$built$layout$coord
  result <- list()
  for (index in seq_along(panel$built$data)) {
    geom <- panel$built$plot$layers[[index]]
    # Tile-only residue layers have no glyphs on the final device.
    if (inherits(geom$geom, 'GeomResidue') && identical(geom$geom_params$representation, 'tile'))
      next
    layer <- panel$built$data[[index]]
    if (!all(c('x', 'y', 'label', 'size') %in% names(layer))) next
    if ('.component' %in% names(layer)) layer <- layer[layer$.component %in%
      c('text', 'arc_text', 'track_axis_text', 'track_axis_title', 'label'), , drop = FALSE]
    layer <- layer[!is.na(layer$label) & nzchar(as.character(layer$label)), , drop = FALSE]
    if (!nrow(layer)) next
    points_per_unit <- switch(geom$geom_params$size.unit %||% 'mm',
      mm = 72.27/25.4, cm = 72.27/2.54, 'in' = 72.27, pt = 1, pc = 12, 72.27/25.4)
    justify <- ggchord_ggplot2_private("compute_just")
    # Coordinates and justification belong to the row's own facet. Retain
    # the layer's original row order when merging the measured envelopes.
    facets <- as.integer(layer$PANEL %||% rep(1L, nrow(layer)))
    layer_result <- vector("list", nrow(layer))
    for (rows in split(seq_len(nrow(layer)), facets)) {
      facet <- facets[rows[1L]]
      bounds <- ggchord_fusion_panel_bounds(panel$context, facet)
      params <- panel$built$layout$panel_params[[facet]]
      part <- layer[rows, , drop = FALSE]
      xy <- coordinate$transform(part, params)
      # Use the same installed ggplot2 resolver as GeomText for inward/outward
      # justification; do not approximate it differently in composition space.
      if ('hjust' %in% names(xy)) part$hjust <- justify(xy$hjust, xy$x, xy$y, xy$angle %||% 0)
      if ('vjust' %in% names(xy)) part$vjust <- justify(xy$vjust, xy$y, xy$x, xy$angle %||% 0)
      # Device/font context is fixed for this facet. Repeated labels with
      # identical typography need a single measurement even if their
      # positions, orientation or justification differ.
      style <- part[intersect(c("label", "size", "family", "fontface", "lineheight"), names(part))]
      glyph_index <- seq_len(nrow(part))
      if (all(vapply(style, function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
        keys <- do.call(paste, c(unname(lapply(style, function(x) match(x, x))), sep = ":"))
        glyph_index <- match(keys, keys)
      }
      glyph_metrics <- vector("list", nrow(part))
      # Native Grid has independent Cartesian x/y transforms. Measure the
      # same cell corners in two vector transforms rather than creating
      # another two-row geometry table for every residue.
      cell_width <- cell_height <- NULL
      if (inherits(geom$geom, 'GeomResidue') &&
          identical(class(coordinate)[1L], "CoordGrid") &&
          all(is.finite(part$x)) && all(is.finite(as.numeric(part$y)))) {
        lo <- coordinate$transform(data.frame(x = part$x - .46,
          y = as.numeric(part$y) - .4), params)
        hi <- coordinate$transform(data.frame(x = part$x + .46,
          y = as.numeric(part$y) + .4), params)
        cell_width <- abs(hi$x - lo$x) * diff(bounds[1:2])
        cell_height <- abs(hi$y - lo$y) * diff(bounds[3:4])
      }
      for (i in seq_len(nrow(part))) {
        d <- part[i, , drop = FALSE]
        if ('alpha' %in% names(d) && !is.na(d$alpha) && d$alpha == 0) next
        if ('colour' %in% names(d) && (is.na(d$colour) ||
            col2rgb(d$colour, alpha = TRUE)[4L] == 0)) next
        scalar <- function(name, default) if (name %in% names(d)) d[[name]][[1L]] else default
        dimensions <- glyph_metrics[[glyph_index[i]]]
        if (is.null(dimensions)) {
          label <- if (isTRUE(geom$geom_params$parse)) parse(text = as.character(d$label)) else d$label
          glyph <- textGrob(label, gp = gpar(
            fontsize = as.numeric(d$size)*points_per_unit, fontfamily = scalar('family', ''),
            fontface = scalar('fontface', 'plain'), lineheight = scalar('lineheight', 1.2)))
          dimensions <- c(convertWidth(grobWidth(glyph), 'mm', TRUE),
            convertHeight(grobHeight(glyph), 'mm', TRUE))
          glyph_metrics[[glyph_index[i]]] <- dimensions
        }
        w <- dimensions[1L]
        h <- dimensions[2L]
        if (inherits(geom$geom, 'GeomResidue')) {
          if (is.null(cell_width)) {
            corners <- d[rep(1L, 2L), , drop = FALSE]
            corners$x <- d$x + c(-.46, .46); corners$y <- as.numeric(d$y) + c(-.4, .4)
            corners <- coordinate$transform(corners, params)
            width <- abs(diff(corners$x))*diff(bounds[1:2])
            height <- abs(diff(corners$y))*diff(bounds[3:4])
          } else {
            width <- cell_width[i]
            height <- cell_height[i]
          }
          if (width < w*1.15 || height < h*1.15) next
        }
        if (inherits(geom$geom, 'GeomLabel')) {
          padding <- geom$geom_params$label.padding %||% unit(.25, 'lines')
          pushViewport(viewport(gp = gpar(fontsize = as.numeric(d$size)*points_per_unit)))
          pad <- convertUnit(padding, 'mm', valueOnly = TRUE)
          popViewport()
          w <- w + 2*pad; h <- h + 2*pad
        }
        angle <- scalar('angle', 0)*pi/180
        x <- c(-scalar('hjust', .5), 1-scalar('hjust', .5))*w
        y <- c(-scalar('vjust', .5), 1-scalar('vjust', .5))*h
        corners <- as.matrix(expand.grid(x = x, y = y)) %*%
          matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2, 2, byrow = TRUE)
        arc <- isTRUE(scalar('.draw_as_arc', FALSE)) || identical(scalar('.component', ''), 'arc_text')
        if (arc) corners <- rbind(c(-w-h, -w-h), c(w+h, w+h))
        center <- c(bounds[1]+xy$x[i]*diff(bounds[1:2]), bounds[3]+xy$y[i]*diff(bounds[3:4]))
        if (any(!is.finite(c(center, corners)))) next
        layer_result[[rows[i]]] <- data.frame(panel_id = id, kind = 'text',
          xmin = center[1]+min(corners[, 1]), xmax = center[1]+max(corners[, 1]),
          ymin = center[2]+min(corners[, 2]), ymax = center[2]+max(corners[, 2]),
          measurement = if (arc) 'conservative_arc_envelope' else 'device_text_envelope')
      }
    }
    result <- c(result, layer_result)
  }
  ggchord_rbind_fill(result) %||% data.frame()
}

# Resolve guide-cell bounds through the same gtable layout as the final panel.
ggchord_fusion_guide_obstacles <- function(table, id, origin) {
  at <- which(grepl('^(guide-box|title$|subtitle$|caption$|tag$|xlab|ylab|axis-)', table$layout$name) &
    !vapply(table$grobs, inherits, logical(1), 'zeroGrob'))
  if (!length(at)) return(data.frame())
  pushViewport(viewport(layout = grid::grid.layout(
    length(table$heights), length(table$widths), widths = table$widths,
    heights = table$heights, respect = table$respect)))
  on.exit(popViewport())
  boxes <- ggchord_rbind_fill(lapply(at, function(i) {
    entry <- table$layout[i, ]
    pushViewport(viewport(layout.pos.row = seq.int(entry$t, entry$b),
      layout.pos.col = seq.int(entry$l, entry$r)))
    on.exit(popViewport())
    lo <- grid::deviceLoc(unit(0, 'npc'), unit(0, 'npc'), valueOnly = TRUE)
    hi <- grid::deviceLoc(unit(1, 'npc'), unit(1, 'npc'), valueOnly = TRUE)
    measurement <- 'resolved_gtable_cell'
    grob <- table$grobs[[i]]
    if (entry$name %in% c('title','subtitle','caption','tag') &&
        inherits(grob,'titleGrob') && length(grob$children)==1L &&
        inherits(grob$children[[1L]],'text')) {
      # A native heading cell includes unused horizontal space. Route around
      # the actual glyphs, preserving their margins, justification and font.
      text <- grob$children[[1L]]
      lo <- grid::deviceLoc(grid::grobX(text,180),grid::grobY(text,270),valueOnly=TRUE)
      hi <- grid::deviceLoc(grid::grobX(text,0),grid::grobY(text,90),valueOnly=TRUE)
      measurement <- 'native_heading_glyphs'
    }
    data.frame(panel_id = id, kind = if (grepl('^guide-box', entry$name)) 'guide' else
      if (grepl('^(axis-|xlab|ylab)', entry$name)) 'axis' else 'decoration', xmin = lo$x*25.4-origin[1],
      xmax = hi$x*25.4-origin[1], ymin = lo$y*25.4-origin[2], ymax = hi$y*25.4-origin[2],
      measurement = measurement)
  }))
  # Empty native axis/title cells can contain non-zeroGrob wrappers while
  # occupying no area. They are not furniture obstacles: treating their
  # centre as an enclosed box falsely blocks even a clear interval ribbon.
  boxes[is.finite(boxes$xmin) & is.finite(boxes$xmax) &
    is.finite(boxes$ymin) & is.finite(boxes$ymax) &
    boxes$xmax - boxes$xmin > 1e-7 & boxes$ymax - boxes$ymin > 1e-7, , drop = FALSE]
}

