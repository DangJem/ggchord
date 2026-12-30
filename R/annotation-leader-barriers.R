# Actual directed native paths, shared by placement and measured routing.
ggchord_annotation_leader_segments <- function(registry) {
  parts <- list()
  for (id in names(registry)) {
    d <- registry[[id]]$gene_label_repel
    if (is.data.frame(d) && nrow(d)) {
      at <- which(d$.component %in% 'segment' & is.finite(d$source_row))
      if (length(at)) parts[[length(parts)+1L]] <- data.frame(owner = id,
        component = 'gene_label_repel', source = d$source_row[at],
        x1 = d$x[at], y1 = d$y[at], x2 = d$xend[at], y2 = d$yend[at])
    }
    d <- registry[[id]]$restriction_site
    if (is.data.frame(d) && nrow(d)) {
      at <- which(d$restriction_component %in% 'leader' & is.finite(d$source_row))
      for (source in unique(d$source_row[at])) {
        rows <- at[d$source_row[at] == source]
        if (length(rows) < 2L) next
        parts[[length(parts)+1L]] <- data.frame(owner = id,
          component = 'restriction_site', source = source,
          x1 = head(d$x[rows], -1), y1 = head(d$y[rows], -1),
          x2 = tail(d$x[rows], -1), y2 = tail(d$y[rows], -1))
      }
    }
    d <- registry[[id]]$domain_label
    if (is.data.frame(d) && nrow(d)) {
      at <- which(d$.component %in% "leader" & is.finite(d$source_row))
      if (length(at)) parts[[length(parts) + 1L]] <- data.frame(owner = id,
        component = "domain_label", source = d$source_row[at],
        x1 = d$x[at], y1 = d$y[at], x2 = d$xend[at], y2 = d$yend[at])
    }
  }
  all <- ggchord_rbind_fill(parts) %||% data.frame()
  if (nrow(all)) all <- all[complete.cases(all) &
    (all$x1 != all$x2 | all$y1 != all$y2), , drop = FALSE]
  all
}

# Fixed directed roots are obstacles for text placement. Mutable shoulders are
# deliberately absent so rerouting cannot change an axis obstacle afterwards.
ggchord_annotation_leader_roots <- function(registry) {
  segments <- ggchord_annotation_leader_segments(registry)
  roots <- list()
  if (nrow(segments)) {
    keys <- paste(segments$owner, segments$component, segments$source, sep = '\r')
    for (key in unique(keys)) {
      path <- segments[keys == key, , drop = FALSE]
      starts <- vapply(seq_len(nrow(path)), function(i) !any(
        (path$x2-path$x1[i])^2+(path$y2-path$y1[i])^2 < 1e-18), logical(1))
      point <- if (sum(starts) == 1L) c(path$x1[starts], path$y1[starts]) else NULL
      if (is.null(point)) {
        geometry <- registry[[path$owner[1L]]][[path$component[1L]]]
        if (all(c('anchor_x', 'anchor_y') %in% names(geometry))) {
          anchors <- unique(geometry[geometry$source_row %in% path$source[1L],
            c('anchor_x', 'anchor_y'), drop = FALSE])
          anchors <- anchors[complete.cases(anchors), , drop = FALSE]
          if (nrow(anchors) == 1L) point <- unlist(anchors, use.names = FALSE)
        }
      }
      if (length(point) == 2L && all(is.finite(point))) roots[[length(roots)+1L]] <-
        data.frame(x0 = point[1L], y0 = point[2L], x1 = point[1L], y1 = point[2L])
    }
  }
  # External feature names have a fixed radial exit through the backbone.
  # Reserve that short channel, not a mutable shoulder or the entire route,
  # so automatic axis strings do not occupy the exit and cause a feedback loop.
  backbone <- unlist(lapply(registry, function(owner) {
    d <- owner[["seq"]]
    if (!is.data.frame(d) || !nrow(d)) return(numeric())
    sqrt(d$x^2+d$y^2)
  }), use.names = FALSE)
  if (length(backbone)) for (owner in registry) {
    legacy <- owner$gene_label_repel
    current <- owner$domain_label
    d <- ggchord_rbind_fill(list(
      if (NROW(legacy)) legacy[legacy$.component %in% "text" &
        legacy$feature_label_mode %in% "external", , drop = FALSE],
      if (NROW(current)) current[current$.component %in% "text" &
        current$.perimeter_callout %in% TRUE, , drop = FALSE]))
    if (!NROW(d)) next
    radius <- sqrt(d$anchor_x^2+d$anchor_y^2)
    exit <- max(backbone)+.055
    keep <- is.finite(radius) & radius>0 & radius<max(backbone)
    d <- d[keep, , drop = FALSE]; radius <- radius[keep]
    if (nrow(d)) roots[[length(roots)+1L]] <- data.frame(
      x0 = d$anchor_x, y0 = d$anchor_y,
      x1 = d$anchor_x*exit/radius, y1 = d$anchor_y*exit/radius)
  }
  ggchord_rbind_fill(roots) %||% data.frame(x0 = numeric(), y0 = numeric(),
    x1 = numeric(), y1 = numeric())
}

# Only add groups met by a proposal. Final validation also checks rotated
# outlines, so axis-aligned visibility bounds only guide the search.
ggchord_search_annotation_detour <- function(start, end, obstacles, barriers, canvas,
    groups, clearance) {
  active <- which(ggchord_route_segment_hits(start, end, obstacles))
  barrier_groups <- paste(barriers$owner, barriers$component, barriers$source, sep = '\r')
  active_barriers <- which(ggchord_route_segment_crossings(start, end, barriers))
  active_barriers <- which(barrier_groups %in% barrier_groups[active_barriers])
  for (attempt in seq_len(length(unique(groups)) + length(unique(barrier_groups)) + 1L)) {
    route <- ggchord_route_shortest(start, end, obstacles[active, , drop = FALSE],
      canvas, clearance = clearance, barriers = barriers[active_barriers, , drop = FALSE])
    if (is.null(route)) return(NULL)
    touched <- unique(unlist(lapply(seq_len(nrow(route) - 1L), function(i)
      which(ggchord_route_segment_hits(route[i, ], route[i + 1L, ], obstacles)))))
    crossed <- unique(unlist(lapply(seq_len(nrow(route) - 1L), function(i)
      which(ggchord_route_segment_crossings(route[i, ], route[i + 1L, ], barriers)))))
    if (!length(touched) && !length(crossed)) return(route)
    newer <- which(groups %in% groups[union(active, touched)])
    newer_barriers <- which(barrier_groups %in% barrier_groups[union(active_barriers, crossed)])
    if (length(newer) <= length(active) && length(newer_barriers) <= length(active_barriers)) break
    active <- newer
    active_barriers <- newer_barriers
  }
  NULL
}

ggchord_leader_polyline_segments <- function(route) {
  data.frame(x0 = head(route[, 1L], -1L), y0 = head(route[, 2L], -1L),
    x1 = tail(route[, 1L], -1L), y1 = tail(route[, 2L], -1L))
}

# A shortest path can trace several obstacle corners. An exterior callout
# needs just one shoulder: extend the visible directions at both ends and
# test their intersections as well as the corners themselves.
ggchord_leader_one_bend <- function(route, boxes, barriers, canvas) {
  if (NROW(route) <= 3L) return(route)
  start <- route[1L, ]; end <- route[nrow(route), ]
  corners <- route[-c(1L, nrow(route)), , drop = FALSE]
  visible_start <- !ggchord_route_targets_blocked(start, corners, boxes, barriers)
  visible_end <- !ggchord_route_targets_blocked(end, corners, boxes, barriers)
  from <- sweep(corners[visible_start, , drop = FALSE], 2L, start)
  to <- sweep(corners[visible_end, , drop = FALSE], 2L, end)
  if (!nrow(from) || !nrow(to)) return(NULL)
  delta <- end - start
  intersections <- lapply(seq_len(nrow(from)), function(i) {
    den <- from[i, 1L] * to[, 2L] - from[i, 2L] * to[, 1L]
    at <- which(abs(den) > 1e-10)
    step <- (delta[1L] * to[at, 2L] - delta[2L] * to[at, 1L]) / den[at]
    back <- (delta[1L] * from[i, 2L] - delta[2L] * from[i, 1L]) / den[at]
    sweep(outer(step[step > 0 & back > 0], from[i, ]), 2L, start, "+")
  })
  bends <- unique(rbind(corners[visible_start & visible_end, , drop = FALSE],
    do.call(rbind, intersections)))
  bends <- bends[bends[, 1L] >= 0 & bends[, 1L] <= canvas[1L] &
    bends[, 2L] >= 0 & bends[, 2L] <= canvas[2L], , drop = FALSE]
  clear <- !ggchord_route_targets_blocked(start, bends, boxes, barriers) &
    !ggchord_route_targets_blocked(end, bends, boxes, barriers)
  if (!any(clear)) return(NULL)
  bends <- bends[clear, , drop = FALSE]
  distance <- sqrt(rowSums(sweep(bends, 2L, start)^2)) + sqrt(rowSums(sweep(bends, 2L, end)^2))
  rbind(start, bends[which.min(distance), ], end)
}

# A contour leader can move its shoulder along the original outward ray.
# Keep the same source, text edge and visible turn while clearing obstacles.
ggchord_contour_detour <- function(start, shoulder, end, boxes, barriers, canvas) {
  stem <- shoulder - start
  depth <- sqrt(sum(stem^2))
  if (!is.finite(depth) || depth <= 0) return(NULL)
  direction <- stem / depth
  length_to_end <- sqrt(sum((end - start)^2))
  depths <- unique(c(depth * c(1, .85, 1.15, .65, 1.35, .4, 1.6),
    seq(0, length_to_end, length.out = 21L)))
  depths <- depths[depths > .25 / 25.4]
  bends <- sweep(outer(depths, direction), 2L, start, "+")
  final <- sweep(-bends, 2L, end, "+")
  turn <- function(dx, dy) abs(atan2(direction[1L] * dy - direction[2L] * dx,
    direction[1L] * dx + direction[2L] * dy))
  original_turn <- turn(end[1L] - shoulder[1L], end[2L] - shoulder[2L])
  angles <- turn(final[, 1L], final[, 2L])
  min_turn <- min(pi / 8, original_turn, pi - original_turn)
  usable <- angles >= max(.01, min_turn) & pi - angles >= max(.01, min_turn) &
    rowSums(final^2) >= pmax(.25 / 25.4, depths)^2 &
    bends[, 1L] >= 0 & bends[, 1L] <= canvas[1L] &
    bends[, 2L] >= 0 & bends[, 2L] <= canvas[2L]
  bends <- bends[usable, , drop = FALSE]
  clear <- !ggchord_route_targets_blocked(start, bends, boxes, barriers) &
    !ggchord_route_targets_blocked(end, bends, boxes, barriers)
  if (!any(clear)) return(NULL)
  bends <- bends[clear, , drop = FALSE]
  nearest <- which.min(rowSums(sweep(bends, 2L, shoulder)^2))
  rbind(start, bends[nearest, ], end)
}

# A detour may reach the target from the other side. End at the first
# painted edge it reaches, before it can pass through its own text.
ggchord_stop_detour_at_label <- function(route, boxes, gap) {
  segments <- ggchord_leader_polyline_segments(route)
  if (!ggchord_inner_leader_hits(segments, boxes)) return(route)
  for (i in seq_len(nrow(segments))) {
    hits <- ggchord_inner_leader_intervals(segments[i, , drop = FALSE], boxes)
    if (!nrow(hits)) next
    delta <- route[i + 1L, ] - route[i, ]
    end <- min(hits$start) - gap / sqrt(sum(delta^2))
    if (end <= 0) return(if (i > 1L) route[seq_len(i), , drop = FALSE] else NULL)
    route <- route[seq_len(i + 1L), , drop = FALSE]
    route[i + 1L, ] <- route[i, ] + end * delta
    return(route)
  }
  route
}

# Route collided annotation callouts around text and other leaders.
# Text positions and directed source attachments stay fixed.
ggchord_detour_crossing_leaders <- function(registry, layout) {
  crosses <- function(path, others) nrow(others) > 0L && any(vapply(seq_len(nrow(path)), function(i)
    any(ggchord_route_segment_crossings(c(path$x1[i], path$y1[i]),
      c(path$x2[i], path$y2[i]), others)), logical(1)))
  leaders <- ggchord_annotation_leader_segments(registry)
  if (!nrow(leaders)) return(registry)
  routing_context <- function(current) {
    metric <- if (current) ggchord_annotation_metric(layout) * 25.4 else c(1, 1)
    units <- if (current) 1 else layout$text_units_per_inch %||% .35
    # All domain labels now have placements. Use the axis glyphs after their
    # clearance from the fixed exits, at the positions used by the renderer.
    boxes <- ggchord_annotation_text_obstacles(registry, layout, scale = metric,
      painted = current, clear_axis = current)
    clearance <- .25 * units / 25.4
    extent <- range(c(boxes$xmin, boxes$xmax, boxes$ymin, boxes$ymax,
      leaders$x1 / metric[1L], leaders$y1 / metric[2L],
      leaders$x2 / metric[1L], leaders$y2 / metric[2L]), finite = TRUE)
    margin <- max(clearance * 4, diff(extent) * .05)
    origin <- rep(extent[1L] - margin, 2L)
    bounds <- boxes[c("xmin", "xmax", "ymin", "ymax")]
    bounds$xmin <- bounds$xmin - origin[1L]; bounds$xmax <- bounds$xmax - origin[1L]
    bounds$ymin <- bounds$ymin - origin[2L]; bounds$ymax <- bounds$ymax - origin[2L]
    list(metric = metric, units = units, boxes = boxes, clearance = clearance,
      origin = origin, canvas = rep(diff(extent) + 2 * margin, 2L),
      bounds = bounds, box_geometry = ggchord_leader_box_geometry(boxes))
  }
  components <- intersect(c("gene_label_repel", "restriction_site", "domain_label"),
    leaders$component)
  contexts <- list()
  brackets <- NULL
  if ("domain_label" %in% components) contexts$current <- routing_context(TRUE)
  if (any(components != "domain_label")) contexts$legacy <- routing_context(FALSE)
  for (owner in names(registry)) for (component in components) {
    geometry <- registry[[owner]][[component]]
    if (!is.data.frame(geometry) || !nrow(geometry)) next
    current <- component == "domain_label"
    context <- if (current) contexts$current else contexts$legacy
    metric <- context$metric
    units <- context$units
    boxes <- context$boxes
    clearance <- context$clearance
    origin <- context$origin
    canvas <- context$canvas
    if (component == "gene_label_repel" && "label_layout" %in% names(geometry) &&
        any(geometry$label_layout %in% "feature")) next
    sources <- if (component %in% c('gene_label_repel', 'domain_label'))
      unique(geometry$source_row[geometry$.component %in% 'text']) else
      unique(geometry$source_row[geometry$restriction_component %in% 'leader'])
    for (source in sources[!is.na(sources)]) {
      if (component == "domain_label") {
        label <- geometry[geometry$.component == "text" & geometry$source_row == source, , drop = FALSE]
        if (!NROW(label) || !all(label$.leader_policy %in% "auto")) next
        # Inner names are placed together with their simple source ray.
        # Necessary text crossings are drawn below the text as dashed lines;
        # a visibility-graph detour would destroy that reading relationship.
        if (label$annotation_side[1L] %in% "inner") next
      }
      own <- leaders$owner == owner & leaders$component == component & leaders$source == source
      path <- leaders[own, , drop = FALSE]; others <- leaders[!own, , drop = FALSE]
      if (!nrow(path)) next
      own_text <- boxes$owner == owner & !is.na(boxes$source_row) & boxes$source_row == source
      segments <- data.frame(x0 = path$x1 / metric[1L], y0 = path$y1 / metric[2L],
        x1 = path$x2 / metric[1L], y1 = path$y2 / metric[2L])
      text_blocked <- ggchord_inner_leader_hits(segments, boxes[!own_text, , drop = FALSE],
        box_geometry = lapply(context$box_geometry, `[`, !own_text))
      if (!text_blocked && !crosses(path, others)) next
      # Infer directed chain ends from adjacency, rather than guessing from
      # radius, text distance or the storage order of replacement segments.
      starts <- vapply(seq_len(nrow(path)), function(i) !any(
        (path$x2-path$x1[i])^2+(path$y2-path$y1[i])^2 < 1e-18), logical(1))
      ends <- vapply(seq_len(nrow(path)), function(i) !any(
        (path$x1-path$x2[i])^2+(path$y1-path$y2[i])^2 < 1e-18), logical(1))
      status <- if (text_blocked) 'text_unresolved' else 'crossing_unresolved'
      if (sum(starts) == 1L && sum(ends) == 1L) {
        start <- c(path$x1[starts], path$y1[starts]); end <- c(path$x2[ends], path$y2[ends])
        contour <- current && isTRUE(label$.contour_elbow[1L])
        if (contour) shoulder <- c(path$x2[starts], path$y2[starts])
        bounds <- context$bounds
        obstacles <- bounds[!own_text, , drop = FALSE]
        barriers <- others
        if (contour) {
          if (is.null(brackets)) brackets <- ggchord_rbind_fill(lapply(registry, function(owner) {
            data <- owner$domain_label
            rows <- which(data$.component %in% "repeat_bracket")
            if (length(rows)) data.frame(x1 = data$x[rows], y1 = data$y[rows],
              x2 = data$xend[rows], y2 = data$yend[rows])
          })) %||% data.frame()
          if (nrow(brackets)) barriers <- ggchord_rbind_fill(list(others, brackets))
        }
        barriers$x1 <- barriers$x1 / metric[1L] - origin[1L]
        barriers$x2 <- barriers$x2 / metric[1L] - origin[1L]
        barriers$y1 <- barriers$y1 / metric[2L] - origin[2L]
        barriers$y2 <- barriers$y2 / metric[2L] - origin[2L]
        groups <- boxes$text_object[!own_text]
        old_length <- sum(sqrt((segments$x1 - segments$x0)^2 + (segments$y1 - segments$y0)^2))
        # A fixed endpoint can sit in the auxiliary AABB buffer while it is
        # outside the paint. Tighten only the search margin on a retry.
        padding <- if (current) clearance * c(1, .5, .1) else clearance
        for (buffer in padding) {
          route <- if (contour)
            ggchord_contour_detour(start / metric - origin, shoulder / metric - origin,
              end / metric - origin, rbind(ggchord_route_inflate(obstacles, buffer),
                bounds[own_text, , drop = FALSE]), barriers, canvas) else
            ggchord_search_annotation_detour(start / metric - origin, end / metric - origin,
              obstacles, barriers, canvas, groups, buffer)
          if (current && label$annotation_side[1L] %in% "outer" && NROW(route) > 3L)
            route <- ggchord_leader_one_bend(route, ggchord_route_inflate(obstacles, buffer),
              barriers, canvas)
          if (is.null(route)) next
          route <- sweep(route, 2L, origin, '+')
          if (current && !contour) route <- ggchord_stop_detour_at_label(route, boxes[own_text, , drop = FALSE],
            .05 / 25.4)
          if (is.null(route)) next
          physical <- ggchord_leader_polyline_segments(route)
          new_length <- sum(sqrt((physical$x1 - physical$x0)^2 + (physical$y1 - physical$y0)^2))
          route <- sweep(route, 2L, metric, '*')
          route[1L, ] <- start
          segments <- ggchord_leader_polyline_segments(route)
          trial <- data.frame(x1 = segments$x0, y1 = segments$y0, x2 = segments$x1, y2 = segments$y1)
          # Recheck all text, including the final label: contact at its edge
          # is allowed, running through its interior is not.
          inside <- TRUE
          if (component == "domain_label" && label$annotation_side[1L] %in% "inner") {
            radius <- layout$backbone_bounds$inner[match(label$seq_id[1L], layout$backbone_bounds$seq_id)]
            inside <- length(radius) == 1L && is.finite(radius) &&
              all(rowSums(route^2) <= radius^2 + 1e-8)
          }
          if (inside && new_length <= old_length*3+5*units/25.4 && !crosses(trial, others) &&
              !ggchord_inner_leader_hits(physical, boxes, box_geometry = context$box_geometry)) {
            if (component %in% c('gene_label_repel', 'domain_label')) {
              at <- which(geometry$.component %in% c('segment', 'leader') & geometry$source_row == source)
              replacement <- geometry[rep(at[1], nrow(segments)), , drop = FALSE]
              replacement$x <- segments$x0; replacement$y <- segments$y0
              replacement$xend <- segments$x1; replacement$yend <- segments$y1
              for (pair in list(c('x0', 'x'), c('y0', 'y'), c('x1', 'xend'), c('y1', 'yend')))
                if (pair[1] %in% names(replacement)) replacement[[pair[1]]] <- replacement[[pair[2]]]
            } else {
              at <- which(geometry$restriction_component %in% 'leader' & geometry$source_row == source)
              replacement <- geometry[rep(at[1], nrow(route)), , drop = FALSE]
              replacement$x <- route[, 1]; replacement$y <- route[, 2]
            }
            geometry <- ggchord_rbind_fill(list(geometry[-at, , drop = FALSE], replacement))
            status <- if (text_blocked) 'text_detour' else 'crossing_detour'
            break
          }
        }
      }
      if (!'leader_route_status' %in% names(geometry)) geometry$leader_route_status <- NA_character_
      geometry$leader_route_status[!is.na(geometry$source_row) & geometry$source_row == source] <- status
      registry[[owner]][[component]] <- geometry
      # All other paths are still current. Only an accepted detour can
      # change the segment geometry seen by the next source.
      if (status %in% c("text_detour", "crossing_detour"))
        leaders <- ggchord_annotation_leader_segments(registry)
    }
  }
  ggchord_space_contour_leaders(registry, layout)
}
