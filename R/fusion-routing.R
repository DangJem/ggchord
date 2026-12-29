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
  has_b <- !is.null(boxes) && nrow(boxes) > 0L
  has_l <- !is.null(barriers) && nrow(barriers) > 0L
  if (!has_b && !has_l) return(rep(FALSE, n))
  .Call(
    c_route_targets_blocked,
    as.double(a[1L]), as.double(a[2L]),
    as.double(targets[, 1L]), as.double(targets[, 2L]),
    if (has_b) as.double(boxes$xmin) else numeric(),
    if (has_b) as.double(boxes$xmax) else numeric(),
    if (has_b) as.double(boxes$ymin) else numeric(),
    if (has_b) as.double(boxes$ymax) else numeric(),
    if (has_l) as.double(barriers$x1) else numeric(),
    if (has_l) as.double(barriers$y1) else numeric(),
    if (has_l) as.double(barriers$x2) else numeric(),
    if (has_l) as.double(barriers$y2) else numeric(),
    as.double(tolerance)
  )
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
  np <- nrow(padded)
  corners <- if (np > 0L) {
    cbind(
      x = as.double(rbind(padded$xmin, padded$xmax, padded$xmin, padded$xmax)),
      y = as.double(rbind(padded$ymin, padded$ymin, padded$ymax, padded$ymax))
    )
  } else matrix(numeric(), ncol = 2L)
  if (!is.null(barriers) && nrow(barriers)) {
    ex <- c(barriers$x1, barriers$x2)
    ey <- c(barriers$y1, barriers$y2)
    near <- cbind(
      x = as.double(rbind(ex - clearance, ex + clearance, ex - clearance, ex + clearance)),
      y = as.double(rbind(ey - clearance, ey - clearance, ey + clearance, ey + clearance))
    )
    corners <- rbind(corners, near)
  }
  corners <- corners[corners[, 1] >= clearance & corners[, 1] <= canvas[1] - clearance &
    corners[, 2] >= clearance & corners[, 2] <= canvas[2] - clearance, , drop = FALSE]
  nodes <- unique(rbind(start, end, corners))
  has_b <- nrow(padded) > 0L
  has_l <- !is.null(barriers) && nrow(barriers) > 0L
  route <- .Call(
    c_route_shortest_dijkstra,
    as.double(nodes[, 1L]), as.double(nodes[, 2L]),
    if (has_b) as.double(padded$xmin) else numeric(),
    if (has_b) as.double(padded$xmax) else numeric(),
    if (has_b) as.double(padded$ymin) else numeric(),
    if (has_b) as.double(padded$ymax) else numeric(),
    if (has_l) as.double(barriers$x1) else numeric(),
    if (has_l) as.double(barriers$y1) else numeric(),
    if (has_l) as.double(barriers$x2) else numeric(),
    if (has_l) as.double(barriers$y2) else numeric(),
    1e-7
  )
  if (!length(route)) return(NULL)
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

