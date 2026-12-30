ggchord_normalize_text_orientation <- function(angle, hjust = .5) {
  angle <- (angle + 360) %% 360
  flip <- angle > 90 & angle < 270
  angle[flip] <- (angle[flip] + 180) %% 360
  hjust[flip] <- 1 - hjust[flip]
  list(angle = angle, hjust = hjust)
}

# Share the available arc of a local text corridor before placing its labels.
# Greedy width-first placement can leave enough total space but no contiguous
# slot for a short neighbour. Ordered least-squares packing moves only the
# congested run; the regular glyph and polygon checks still decide feasibility.
ggchord_inner_label_preferences <- function(gl, metrics, feature_bands,
                                             internal_tracks,
                                             source_bounds,
                                             units_per_inch) {
  preferred <- rep(NA_real_, nrow(gl))
  nearest <- rep(NA_real_, nrow(gl))
  angle <- atan2(gl$anchor_y, gl$anchor_x)
  adjacent <- which(!(gl$feature_label_inside %in% TRUE) &
    !is.na(gl$text) & nzchar(gl$text))
  for (i in adjacent) {
    sid <- as.character(gl$seq_id[i])
    radii <- internal_tracks[[sid]]
    bounds <- source_bounds[[as.character(gl$source_row[i])]]
    clearance <- metrics$h[i] / 2 + .35*units_per_inch/25.4
    if (length(bounds) == 2L) radii <- radii[
      radii + clearance <= bounds["min"] + 1e-9
    ]
    if (length(radii)) nearest[i] <- max(radii)
  }
  eligible <- adjacent[is.finite(nearest[adjacent])]
  groups <- split(eligible, paste(
    gl$seq_id[eligible], gl$lane[eligible],
    format(nearest[eligible], digits = 14),
    sep = "\r"
  ))
  for (members in groups) {
    if (length(members) < 2L) next
    polar <- (angle[members] + 2 * pi) %% (2 * pi)
    ord <- order(polar, members)
    polar <- polar[ord]
    members <- members[ord]
    cut <- which.max(diff(c(polar, polar[1L] + 2 * pi)))
    start <- if (cut == length(members)) 1L else cut + 1L
    order <- c(seq.int(start, length(members)),
      if (start > 1L) seq_len(start - 1L) else integer())
    members <- members[order]
    polar <- polar[order]
    polar <- polar + cumsum(c(0, as.numeric(diff(polar) < 0))) * 2 * pi
    radius <- nearest[members[1L]]
    before <- metrics$w[members] / (2 * radius)
    # Match the two 0.04-inch glyph envelopes and leave a small reading gap.
    # Padding only the whole string underestimates the curved end glyphs.
    gap <- max(.012, units_per_inch * .12) / radius
    fitted <- ggchord_pack_ordered_axis(
      polar, seq_along(polar), before, before, gap
    )
    displacement <- fitted - polar
    # This is a local preference, not permission to move names around the
    # whole map. Dense runs beyond the local arc still use other legal tracks
    # or the established exterior fallback.
    legal <- abs(displacement) <= .50
    preferred[members[legal]] <- angle[members[legal]] + displacement[legal]
  }
  preferred
}

# Intersect a straight leader with the actual oriented glyph envelopes. This
# is also used to stop a prospective leader at its own first glyph, matching
# the renderer's clipping rule before testing the route against other labels.
ggchord_inner_leader_intervals <- function(route, boxes, shrink = 0) {
  spans <- ggchord_clip_glyphs(route$x0, route$y0, route$x1, route$y1,
    boxes$cx, boxes$cy, cos(boxes$angle), sin(boxes$angle),
    pmax(0, (boxes$ow %||% boxes$w) / 2 - shrink),
    pmax(0, (boxes$oh %||% boxes$h) / 2 - shrink))
  list2DF(spans)
}

# Index fixed bounding rectangles in physical coordinates. Each cell stores
# every rectangle that touches it. Oversized or degenerate grids retain the
# ordinary scan. Point/line and polygon footprints share the same broad phase.
ggchord_bounds_index <- function(xmin, xmax, ymin, ymax) {
  n <- length(xmin)
  if (n < 96L) return(NULL)
  rx <- range(xmin, xmax)
  ry <- range(ymin, ymax)
  if (any(!is.finite(c(rx, ry))) || diff(rx) <= 0 || diff(ry) <= 0) return(NULL)
  side <- min(32L, ceiling(sqrt(n / 4)))
  step <- c(diff(rx), diff(ry)) / side
  if (any(!is.finite(step)) || any(step <= 0)) return(NULL)
  cell <- function(x, lower, width) pmax.int(0L,
    pmin.int(side - 1L, floor((x - lower) / width)))
  x0 <- cell(xmin, rx[1L], step[1L])
  x1 <- cell(xmax, rx[1L], step[1L])
  y0 <- cell(ymin, ry[1L], step[2L])
  y1 <- cell(ymax, ry[1L], step[2L])
  nx <- x1 - x0 + 1L
  counts <- nx * (y1 - y0 + 1L)
  if (sum(counts) > 12 * n) return(NULL)
  row <- rep(seq_len(n), times = counts)
  pos <- sequence(counts) - 1L
  cells <- (y0[row] + pos %/% nx[row]) * side + x0[row] + pos %% nx[row] + 1L
  list(side = side, origin = c(rx[1L], ry[1L]), step = step,
    rows = unname(split(row, factor(cells, levels = seq_len(side * side)))))
}

ggchord_bounds_neighbours <- function(index, xr, yr, tolerance = 1e-9) {
  # Use the same margin as the caller's broad phase. An additional
  # roundoff allowance covers the two equivalent ways of finding rotated
  # box extremes (four corners here, two half-extents in the narrow test).
  margin <- tolerance + 16 * .Machine$double.eps * max(1, abs(xr), abs(yr))
  x <- floor((xr + c(-margin, margin) - index$origin[1L]) / index$step[1L])
  y <- floor((yr + c(-margin, margin) - index$origin[2L]) / index$step[2L])
  side <- index$side
  # Clamping an outside query to the edge can add harmless extra rows and
  # includes segments whose maximum falls exactly on the grid boundary.
  x <- pmin.int(side - 1L, pmax.int(0, x))
  y <- pmin.int(side - 1L, pmax.int(0, y))
  x <- seq.int(x[1L], x[2L])
  y <- seq.int(y[1L], y[2L])
  cells <- as.integer(outer(x + 1L, y * side, "+"))
  unique(unlist(index$rows[cells], use.names = FALSE))
}

# Clip one segment against many glyphs or many segments against one glyph.
ggchord_clip_glyphs <- function(x0, y0, x1, y1, cx, cy, cos_a, sin_a, hw, hh, pierced = FALSE) {
  rel_x <- x0 - cx; rel_y <- y0 - cy
  dx <- x1 - x0; dy <- y1 - y0
  ox <- rel_x * cos_a + rel_y * sin_a
  oy <- -rel_x * sin_a + rel_y * cos_a
  vx <- dx * cos_a + dy * sin_a
  vy <- -dx * sin_a + dy * cos_a
  px <- abs(vx) < 1e-10
  py <- abs(vy) < 1e-10
  # A parallel segment inside a slab leaves the full [0, 1] interval.
  # Set the denominator before dividing, including for zero-length lines.
  vx[px] <- 1
  vy[py] <- 1
  x0 <- (-hw - ox) / vx
  x1 <- (hw - ox) / vx
  y0 <- (-hh - oy) / vy
  y1 <- (hh - oy) / vy
  x0[px] <- y0[py] <- 0
  x1[px] <- y1[py] <- 1
  start <- pmax.int(0, pmin.int(x0, x1), pmin.int(y0, y1))
  end <- pmin.int(1, pmax.int(x0, x1), pmax.int(y0, y1))
  valid <- start < end - 1e-10 & !(px & abs(ox) >= hw | py & abs(oy) >= hh)
  if (pierced) return(valid & start < 1 - 1e-7 & end > 1e-7)
  list(start = start[valid], end = end[valid])
}

ggchord_inner_label_leader <- function(candidate, boxes, units_per_inch,
    exterior_radius = NULL, shrink = .03 * units_per_inch) {
  route <- data.frame(x0 = candidate$anchor_x, y0 = candidate$anchor_y,
    x1 = candidate$text_x, y1 = candidate$text_y)
  if (!is.null(exterior_radius)) {
    radius <- sqrt(route$x0^2 + route$y0^2)
    if (!is.finite(radius) || radius < 1e-8) return(route[0, ])
    factor <- max(radius, exterior_radius) / radius
    route$x1 <- route$x0 * factor
    route$y1 <- route$y0 * factor
  } else {
    # Clip at the clearance around the label actually used by its placement.
    own <- ggchord_inner_leader_intervals(route, boxes, shrink = shrink)
    if (nrow(own)) {
      stop <- min(own$start)
      route$x1 <- route$x0 + stop * (route$x1 - route$x0)
      route$y1 <- route$y0 + stop * (route$y1 - route$y0)
    }
  }
  if ((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2 <= 1e-16) {
    route <- route[0, , drop = FALSE]
  }
  route
}

ggchord_leader_box_geometry <- function(boxes) {
  ca <- cos(boxes$angle); sa <- sin(boxes$angle)
  hw <- (boxes$ow %||% boxes$w) / 2
  hh <- (boxes$oh %||% boxes$h) / 2
  ex <- abs(ca) * hw + abs(sa) * hh
  ey <- abs(sa) * hw + abs(ca) * hh
  bx0 <- boxes$cx - ex; bx1 <- boxes$cx + ex
  by0 <- boxes$cy - ey; by1 <- boxes$cy + ey
  valid <- is.finite(bx0) & is.finite(bx1) & is.finite(by0) & is.finite(by1)
  list(ca = ca, sa = sa, hw = hw, hh = hh, bx0 = bx0, bx1 = bx1,
    by0 = by0, by1 = by1, valid = valid)
}

ggchord_leader_segment_bounds <- function(routes) {
  list(xmin = pmin.int(routes$x0, routes$x1), xmax = pmax.int(routes$x0, routes$x1),
    ymin = pmin.int(routes$y0, routes$y1), ymax = pmax.int(routes$y0, routes$y1))
}

ggchord_inner_leader_hits <- function(routes, boxes, route_bounds = NULL, box_geometry = NULL) {
  if (!nrow(routes) || !nrow(boxes)) return(FALSE)
  geometry <- box_geometry %||% ggchord_leader_box_geometry(boxes)
  bounds <- route_bounds %||% ggchord_leader_segment_bounds(routes)
  if (!is.double(bounds$xmin) || !is.double(bounds$ymin))
    bounds <- lapply(bounds, as.double)
  hit <- .Call(c_inner_leader_hits, as.double(routes$x0), as.double(routes$y0),
    as.double(routes$x1), as.double(routes$y1), as.double(boxes$cx), as.double(boxes$cy),
    geometry, bounds)
  if (!is.na(hit)) return(hit)
  ca <- geometry$ca; sa <- geometry$sa; hw <- geometry$hw; hh <- geometry$hh
  bx0 <- geometry$bx0; bx1 <- geometry$bx1; by0 <- geometry$by0; by1 <- geometry$by1
  valid <- geometry$valid
  xmin <- bounds$xmin; xmax <- bounds$xmax; ymin <- bounds$ymin; ymax <- bounds$ymax
  if (!any(valid)) return(FALSE)
  if (nrow(routes) == 1L || nrow(boxes) == 1L) {
    at <- which(valid & bx0 <= xmax + 1e-9 & bx1 >= xmin - 1e-9 &
      by0 <= ymax + 1e-9 & by1 >= ymin - 1e-9)
    if (!length(at)) return(FALSE)
    i <- if (nrow(routes) == 1L) 1L else at
    j <- if (nrow(boxes) == 1L) 1L else at
    hit <- ggchord_clip_glyphs(routes$x0[i], routes$y0[i], routes$x1[i], routes$y1[i],
      boxes$cx[j], boxes$cy[j], ca[j], sa[j], hw[j], hh[j])
    return(any(hit$start < 1 - 1e-7 & hit$end > 1e-7))
  }
  possible <- which(min(bx0[valid]) <= xmax + 1e-9 & max(bx1[valid]) >= xmin - 1e-9 &
    min(by0[valid]) <= ymax + 1e-9 & max(by1[valid]) >= ymin - 1e-9)
  for (i in possible) {
    j <- which(bx0 <= xmax[i] + 1e-9 & bx1 >= xmin[i] - 1e-9 &
      by0 <= ymax[i] + 1e-9 & by1 >= ymin[i] - 1e-9)
    if (!length(j)) next
    hit <- ggchord_clip_glyphs(routes$x0[i], routes$y0[i], routes$x1[i], routes$y1[i],
      boxes$cx[j], boxes$cy[j], ca[j], sa[j], hw[j], hh[j])
    if (any(hit$start < 1 - 1e-7 & hit$end > 1e-7)) return(TRUE)
  }
  FALSE
}

ggchord_inner_leaders_cross <- function(route, placed) {
  if (!nrow(route) || !nrow(placed)) return(FALSE)
  hit <- .Call(c_inner_leaders_cross, as.double(route$x0), as.double(route$y0),
    as.double(route$x1), as.double(route$y1), as.double(placed$x0), as.double(placed$y0),
    as.double(placed$x1), as.double(placed$y1))
  if (!is.na(hit)) return(hit)
  any(vapply(seq_len(nrow(route)), function(i)
    any(ggchord_segments_cross(route$x0[i], route$y0[i], route$x1[i], route$y1[i],
      placed$x0, placed$y0, placed$x1, placed$y1)), logical(1)))
}

# Refine only crowded sectors after the ordinary placement has established
# feasible labels and leaders. All choices still use the measured geometry.
ggchord_circular_callout_groups <- function(angle, half_width, max_group = 9L) {
  order <- order(angle)
  angle <- angle[order]
  half_width <- half_width[order]
  n <- length(angle)
  if (n < 2L) return(list(order))
  next_label <- c(seq.int(2L, n), 1L)
  gaps <- (angle[next_label] - angle) %% (2 * pi)
  clearance <- gaps - half_width - half_width[next_label]
  first <- which.max(clearance)
  indices <- c(if (first < n) seq.int(first + 1L, n), seq_len(first))
  groups <- split(order[indices], cumsum(c(TRUE, head(clearance[indices] > 0, -1L))))
  # Divide large sectors into balanced blocks of consecutive neighbours.
  unlist(lapply(groups, function(group) {
    blocks <- max(1L, ceiling(length(group) / max_group))
    split(group, floor((seq_along(group) - 1L) * blocks / length(group)))
  }), recursive = FALSE, use.names = FALSE)
}

ggchord_callout_bounds_overlap <- function(a, b) {
  a[1L] <= b[2L] + 1e-9 && b[1L] <= a[2L] + 1e-9 &&
    a[3L] <= b[4L] + 1e-9 && b[3L] <= a[4L] + 1e-9
}

# A word has several rotated glyph boxes and a leader has at most a few
# segments. Pack a pool once so a fixed option can test many other options
# in numeric vectors. Each row keeps its option number.
ggchord_callout_pack <- function(pool, part, fields) {
  parts <- lapply(pool, function(item) if (part == "ink") item$ink %||% item$box else item[[part]])
  counts <- vapply(parts, NROW, integer(1))
  out <- lapply(fields, function(field)
    unlist(lapply(parts, `[[`, field), use.names = FALSE))
  names(out) <- fields
  out$owner <- rep(seq_along(pool), counts)
  out$start <- cumsum(counts) - counts
  out$count <- counts
  out
}

ggchord_callout_rows <- function(packed, options) {
  counts <- packed$count[options]
  rep(packed$start[options], counts) + sequence(counts)
}

# Return the owners whose glyph is pierced by the corresponding segment.
# Retain the endpoint and parallel-slab tolerances of the scalar path.
ggchord_callout_pierced <- function(lines, i, boxes, j, owner) {
  angle <- boxes$angle[j]
  ca <- cos(angle); sa <- sin(angle)
  hw <- boxes$ow[j] / 2; hh <- boxes$oh[j] / 2
  x0 <- lines$x0[i]; x1 <- lines$x1[i]
  y0 <- lines$y0[i]; y1 <- lines$y1[i]
  cx <- boxes$cx[j]; cy <- boxes$cy[j]
  ex <- abs(ca)*hw + abs(sa)*hh; ey <- abs(sa)*hw + abs(ca)*hh
  near <- which(cx - ex <= pmax.int(x0,x1) + 1e-9 & cx + ex >= pmin.int(x0,x1) - 1e-9 &
    cy - ey <= pmax.int(y0,y1) + 1e-9 & cy + ey >= pmin.int(y0,y1) - 1e-9)
  if (!length(near)) return(integer())
  # Expand the scalar side only after the word-level bounds accepted a pair.
  if (length(i) > 1L) { x0 <- x0[near]; y0 <- y0[near]; x1 <- x1[near]; y1 <- y1[near] }
  if (length(j) > 1L) { cx <- cx[near]; cy <- cy[near]; ca <- ca[near]; sa <- sa[near]; hw <- hw[near]; hh <- hh[near] }
  hit <- ggchord_clip_glyphs(x0, y0, x1, y1, cx, cy, ca, sa, hw, hh, pierced = TRUE)
  owner[near[which(hit)]]
}

# Candidate leaders of independent callouts use the same contact rule
# in the native beam and in corridor repair. Strict crossing of a path
# and a backbone is a separate diagnostic. A collective bracket is
# already represented by one logical callout and is not compared to itself.
ggchord_callout_path_contacts <- function(left, right, rows = seq_along(right$x0)) {
  if (!length(rows)) return(logical())
  .Call(c_callout_path_contacts,
    as.double(rbind(left$x0, left$y0, left$x1, left$y1)),
    as.double(rbind(right$x0[rows], right$y0[rows], right$x1[rows], right$y1[rows])))
}

ggchord_callout_batch <- function(left, right, bs, reverse, ordered, crossing_cost,
    transposed = FALSE) {
  # Only combinations overlapping on both axes need glyph/segment tests.
  intersects <- function(bounds, peers, k) bounds[1L] <= peers[2L,k] + 1e-9 &
    peers[1L,k] <= bounds[2L] + 1e-9 & bounds[3L] <= peers[4L,k] + 1e-9 &
    peers[3L,k] <= bounds[4L] + 1e-9
  blocked <- rep(FALSE, length(right$track))
  if (ordered) blocked[bs[reverse]] <- TRUE
  near <- bs[!blocked[bs] & intersects(left$box_bounds, right$box_bounds, bs)]
  box <- right$box
  rows <- ggchord_callout_rows(box, near)
  for (i in seq_len(nrow(left$box))) {
    if (!length(rows)) break
    # Preserve the original operand order of the separating-axis sums
    # when the fixed word follows the candidate word.
    hit <- if (transposed)
      ggchord_box_pairs_overlap(box, left$box, rows, rep.int(i, length(rows))) else
      ggchord_box_pairs_overlap(left$box, box, i, rows)
    blocked[box$owner[rows[hit]]] <- TRUE
    rows <- rows[!blocked[box$owner[rows]]]
  }
  line <- right$line
  near <- bs[!blocked[bs] & intersects(left$line_bounds, right$line_bounds, bs)]
  rows <- ggchord_callout_rows(line, near)
  hit <- ggchord_callout_path_contacts(left$line, line, rows)
  blocked[line$owner[rows[which(hit)]]] <- TRUE
  value <- 3 * reverse
  value[blocked[bs]] <- Inf
  pierced <- rep(FALSE, length(blocked))
  ink <- right$ink
  near <- bs[!blocked[bs] & intersects(left$line_bounds, right$box_bounds, bs)]
  rows <- ggchord_callout_rows(ink, near)
  for (i in seq_len(NROW(left$line))) {
    if (!length(rows)) break
    pierced[ggchord_callout_pierced(left$line, i, ink, rows, ink$owner[rows])] <- TRUE
  }
  first <- pierced[bs]
  pierced[] <- FALSE
  near <- bs[!blocked[bs] & intersects(left$box_bounds, right$line_bounds, bs)]
  rows <- ggchord_callout_rows(line, near)
  left_ink <- left$ink %||% left$box
  for (i in seq_len(NROW(left_ink))) {
    if (!length(rows)) break
    pierced[ggchord_callout_pierced(line, rows, left_ink, i, line$owner[rows])] <- TRUE
  }
  value + crossing_cost * (first + pierced[bs])
}

ggchord_choose_circular_callouts <- function(options, angles, beam_width = 0L,
    ordered = FALSE, crossing_cost = 6, pair_cache = NULL) {
  angles <- (angles - angles[1L]) %% (2 * pi)
  n <- length(options)
  if (n >= 2L) {
    # Fast C11 beam + coordinate-descent + adjacent-swap solver (zero R environments)
    opt_counts <- lengths(options)
    if (all(opt_counts > 0L)) {
      opt_starts <- c(0L, cumsum(head(opt_counts, -1L)))
      flat <- unlist(options, recursive = FALSE, use.names = FALSE)
      n_opts <- length(flat)
      opt_cost <- vapply(flat, `[[`, numeric(1L), "cost")
      opt_track <- vapply(flat, `[[`, integer(1L), "track")
      opt_angle <- vapply(flat, `[[`, numeric(1L), "angle")
      box_bounds <- as.double(unlist(lapply(flat, `[[`, "box_bounds"), use.names = FALSE))
      line_bounds <- as.double(unlist(lapply(flat, `[[`, "line_bounds"), use.names = FALSE))

      box_dfs <- lapply(flat, `[[`, "box")
      ink_dfs <- lapply(flat, function(item) item$ink %||% item$box)
      line_dfs <- lapply(flat, `[[`, "line")
      box_cnt <- vapply(box_dfs, NROW, integer(1L))
      ink_cnt <- vapply(ink_dfs, NROW, integer(1L))
      line_cnt <- vapply(line_dfs, NROW, integer(1L))
      box_st <- if (n_opts) c(0L, cumsum(head(box_cnt, -1L))) else integer()
      ink_st <- if (n_opts) c(0L, cumsum(head(ink_cnt, -1L))) else integer()
      line_st <- if (n_opts) c(0L, cumsum(head(line_cnt, -1L))) else integer()

      pack_boxes <- function(dfs, cnt) {
        tot <- sum(cnt)
        if (tot == 0L) return(double())
        xmin <- as.double(unlist(lapply(dfs, `[[`, "xmin"), use.names = FALSE))
        xmax <- as.double(unlist(lapply(dfs, `[[`, "xmax"), use.names = FALSE))
        ymin <- as.double(unlist(lapply(dfs, `[[`, "ymin"), use.names = FALSE))
        ymax <- as.double(unlist(lapply(dfs, `[[`, "ymax"), use.names = FALSE))
        cx <- as.double(unlist(lapply(dfs, `[[`, "cx"), use.names = FALSE))
        cy <- as.double(unlist(lapply(dfs, `[[`, "cy"), use.names = FALSE))
        ang <- as.double(unlist(lapply(dfs, `[[`, "angle"), use.names = FALSE))
        ow <- as.double(unlist(lapply(dfs, `[[`, "ow"), use.names = FALSE))
        oh <- as.double(unlist(lapply(dfs, `[[`, "oh"), use.names = FALSE))
        as.double(rbind(xmin, xmax, ymin, ymax, cx, cy, cos(ang), sin(ang), ow * 0.5, oh * 0.5))
      }
      pack_inks <- function(dfs, cnt) {
        tot <- sum(cnt)
        if (tot == 0L) return(double())
        cx <- as.double(unlist(lapply(dfs, `[[`, "cx"), use.names = FALSE))
        cy <- as.double(unlist(lapply(dfs, `[[`, "cy"), use.names = FALSE))
        ang <- as.double(unlist(lapply(dfs, `[[`, "angle"), use.names = FALSE))
        ow <- as.double(unlist(lapply(dfs, `[[`, "ow"), use.names = FALSE))
        oh <- as.double(unlist(lapply(dfs, `[[`, "oh"), use.names = FALSE))
        as.double(rbind(cx, cy, cos(ang), sin(ang), ow * 0.5, oh * 0.5))
      }
      pack_lines <- function(dfs, cnt) {
        tot <- sum(cnt)
        if (tot == 0L) return(double())
        x0 <- as.double(unlist(lapply(dfs, `[[`, "x0"), use.names = FALSE))
        y0 <- as.double(unlist(lapply(dfs, `[[`, "y0"), use.names = FALSE))
        x1 <- as.double(unlist(lapply(dfs, `[[`, "x1"), use.names = FALSE))
        y1 <- as.double(unlist(lapply(dfs, `[[`, "y1"), use.names = FALSE))
        as.double(rbind(x0, y0, x1, y1))
      }
      sel <- .Call(c_choose_callout_beam,
        as.integer(opt_starts), as.integer(opt_counts), as.double(angles),
        as.double(opt_cost), as.integer(opt_track), as.double(opt_angle),
        box_bounds, line_bounds,
        as.integer(box_st), as.integer(box_cnt), pack_boxes(box_dfs, box_cnt),
        as.integer(ink_st), as.integer(ink_cnt), pack_inks(ink_dfs, ink_cnt),
        as.integer(line_st), as.integer(line_cnt), pack_lines(line_dfs, line_cnt),
        as.integer(beam_width), isTRUE(ordered), as.double(crossing_cost))
      return(if (any(sel != 1L)) sel else NULL)
    }
  }
  costs <- lapply(options, function(x) vapply(x, `[[`, numeric(1L), "cost"))
  tracks <- lapply(options, function(x) vapply(x, `[[`, integer(1L), "track"))
  # Each pair is looked up repeatedly while extending the beam. Reuse the
  # option's precomputed key and store only pairs the search actually visits.
  # A sector can append an exterior option and rerun the search. The old
  # pairs have exactly the same geometry, angles and crossing penalty.
  keys <- Map(function(i, pool) paste(i, seq_along(pool), sep = "/"), seq_len(n), options)
  caches <- pair_cache$rows %||% vector("list", n)
  for (i in seq_len(n)) {
    extra <- length(options[[i]]) - length(caches[[i]])
    if (extra > 0L) caches[[i]] <- c(caches[[i]],
      lapply(seq_len(extra), function(k) new.env(parent = emptyenv())))
  }
  if (!is.null(pair_cache)) pair_cache$rows <- caches
  pair_cost <- function(i, j, a, b) {
    if (i > j) return(pair_cost(j, i, b, a))
    cache <- caches[[i]][[a]]
    key <- keys[[j]][[b]]
    known <- cache[[key]]
    if (!is.null(known)) return(known)
    left <- options[[i]][[a]]
    right <- options[[j]][[b]]
    reverse <- left$track > 0L && left$track == right$track &&
      angles[i] + left$angle > angles[j] + right$angle
    if (ordered && reverse) {
      cache[[key]] <- Inf
      return(Inf)
    }
    overlap <- ggchord_callout_bounds_overlap
    blocked <- (overlap(left$box_bounds, right$box_bounds) &&
      ggchord_boxes_overlap_any(left$box, right$box)) ||
      (overlap(left$line_bounds, right$line_bounds) &&
        any(ggchord_callout_path_contacts(left$line, right$line)))
    value <- Inf
    if (!blocked) {
      value <- crossing_cost * ((overlap(left$line_bounds, right$box_bounds) &&
        ggchord_inner_leader_hits(left$line, right$ink %||% right$box)) +
        (overlap(right$line_bounds, left$box_bounds) &&
        ggchord_inner_leader_hits(right$line, left$ink %||% left$box))) + 3 * reverse
    }
    cache[[key]] <- value
    value
  }
  packed <- new.env(parent = emptyenv())
  packed_pool <- function(j) {
    id <- as.character(j)
    pool <- packed[[id]]
    if (is.null(pool)) {
      boxes <- c("xmin","xmax","ymin","ymax","cx","cy","angle","ow","oh")
      items <- options[[j]]
      pool <- list(box = ggchord_callout_pack(items,"box",boxes),
        ink = ggchord_callout_pack(items,"ink",c("cx","cy","angle","ow","oh")),
        line = ggchord_callout_pack(items,"line",c("x0","y0","x1","y1")),
        box_bounds = vapply(items,`[[`, numeric(4L), "box_bounds"),
        line_bounds = vapply(items,`[[`, numeric(4L), "line_bounds"),
        angle = vapply(items,`[[`, numeric(1L), "angle"), track = tracks[[j]])
      packed[[id]] <- pool
    }
    pool
  }
  pair_values <- function(i, j, a, bs) {
    if (length(bs) == 1L) return(pair_cost(i, j, a, bs))
    transposed <- i > j
    if (transposed) {
      key <- keys[[i]][[a]]
      rows <- caches[[j]][bs]
      values <- vapply(rows, function(row) row[[key]] %||% NA_real_, numeric(1L))
    } else {
      keys_here <- keys[[j]][bs]
      cache <- caches[[i]][[a]]
      values <- unlist(mget(keys_here, cache, ifnotfound = list(NA_real_), inherits = FALSE), use.names = FALSE)
    }
    missing <- which(is.na(values))
    if (length(missing) < 12L) {
      if (length(missing)) values[missing] <- vapply(bs[missing], function(b)
        pair_cost(i, j, a, b), numeric(1L))
    } else {
      pool <- packed_pool(j)
      left <- options[[i]][[a]]
      b <- bs[missing]
      same_track <- left$track > 0L & left$track == pool$track[b]
      reverse <- same_track & if (transposed) angles[i] + left$angle < angles[j] + pool$angle[b] else
        angles[i] + left$angle > angles[j] + pool$angle[b]
      values[missing] <- ggchord_callout_batch(left, pool, b, reverse, ordered, crossing_cost,
        transposed = transposed)
      if (transposed) {
        for (k in missing) rows[[k]][[key]] <- values[k]
      } else list2env(setNames(as.list(values[missing]), keys_here[missing]), cache)
    }
    values
  }
  # For two words the occupied-track penalty is always zero. With
  # nonnegative pair costs, the two unary costs bound all remaining pairs.
  # Preserve the existing 0.25 improvement tolerance.
  if (n == 2L && crossing_cost >= 0 && beam_width > 0L) {
    best <- c(1L, 1L)
    best_score <- costs[[1L]][1L] + costs[[2L]][1L] + pair_cost(1L, 2L, 1L, 1L)
    left <- order(costs[[1L]])
    right <- order(costs[[2L]])
    for (a in left) {
      if (costs[[1L]][a] + costs[[2L]][right[1L]] + .25 >= best_score) break
      bs <- right[which(costs[[1L]][a] + costs[[2L]][right] + .25 < best_score)]
      if (!length(bs)) next
      scores <- costs[[1L]][a] + costs[[2L]][bs] + pair_values(1L, 2L, a, bs)
      k <- which.min(scores)
      if (length(k) && scores[k] + .25 < best_score) {
        best <- c(a, bs[k])
        best_score <- scores[k]
      }
    }
    return(if (any(best != 1L)) best else NULL)
  }
  selected <- rep(1L, n)
  marginal <- function(i, others) {
    cost <- costs[[i]]
    available <- seq_along(cost)
    # Accumulate in the original neighbour order, using packed comparisons
    # on either side of this word.
    for (j in others) {
      if (!length(available)) break
      pair <- pair_values(j, i, selected[j], available)
      cost[available] <- cost[available] + pair
      available <- available[is.finite(cost[available])]
    }
    cost
  }
  used_tracks <- function(trial) {
    used <- unique(vapply(which(trial > 0L), function(i) tracks[[i]][trial[i]], integer(1L)))
    used[used > 0L]
  }
  track_cost <- function(trial) 3 * max(0, length(used_tracks(trial)) - 2L)
  with_track <- function(used, track)
    3 * pmax.int(0L, length(used) + (track > 0L & !track %in% used) - 2L)
  # A feasible seed can be trapped when three or more neighbours must move
  # together. Keep several partial assignments so a shared ring can be
  # released without first accepting an overlapping intermediate layout.
  beam <- matrix(0L, nrow = n, ncol = 1L)
  beam_cost <- 0
  if (beam_width > 0L) for (i in seq_len(n)) {
    next_beam <- matrix(integer(), nrow = n, ncol = 0L)
    next_cost <- numeric()
    ordered_options <- order(costs[[i]])
    ordered_values <- costs[[i]][ordered_options]
    cutoff <- Inf
    for (state in seq_along(beam_cost)) {
      used <- used_tracks(beam[, state])
      prior_track_cost <- 3 * max(0, length(used) - 2L)
      # Keep the original candidate order and evaluation order of each sum.
      # Ties still favour a previously retained state at the cutoff.
      lower <- beam_cost[state] + ordered_values + prior_track_cost - prior_track_cost
      keep <- which(is.finite(ordered_values) &
        (crossing_cost < 0 | !is.finite(cutoff) | lower < cutoff))
      a <- ordered_options[keep]
      value <- ordered_values[keep]
      if (i > 1L) for (j in seq_len(i - 1L)) {
        if (!length(a)) break
        value <- value + pair_values(j, i, beam[j, state], a)
        finite <- is.finite(value)
        # Costs from the remaining neighbours cannot lower the final score
        # under the ordinary nonnegative crossing penalty. A partial score
        # at the existing cutoff can no longer enter the beam (stable ties
        # keep the earlier states).
        if (crossing_cost >= 0 && is.finite(cutoff))
          finite <- finite & (beam_cost[state] + value + prior_track_cost - prior_track_cost < cutoff)
        a <- a[finite]
        value <- value[finite]
      }
      if (!length(a)) next
      value <- beam_cost[state] + value + with_track(used, tracks[[i]][a]) - prior_track_cost
      # Materialise only columns that may enter the bounded beam. Keep
      # their candidate order so equal scores have the same stable rank.
      if (is.finite(cutoff)) {
        keep <- value < cutoff
        a <- a[keep]
        value <- value[keep]
      }
      if (!length(a)) next
      trial <- beam[, rep.int(state, length(a)), drop = FALSE]
      trial[i, ] <- a
      next_beam <- cbind(next_beam, trial)
      next_cost <- c(next_cost, value)
      if (length(next_cost) >= beam_width) {
        rank <- head(order(next_cost), beam_width)
        next_beam <- next_beam[, rank, drop = FALSE]
        next_cost <- next_cost[rank]
        cutoff <- next_cost[length(next_cost)]
      }
    }
    rank <- order(next_cost)
    beam <- next_beam[, rank, drop = FALSE]
    beam_cost <- next_cost[rank]
    if (!length(beam_cost)) break
  }
  for (i in c(seq_len(n), rev(seq_len(n)))) {
    others <- setdiff(seq_len(n), i)
    partial <- selected
    partial[i] <- 0L
    track_penalty <- with_track(used_tracks(partial), tracks[[i]])
    # A word already at its unary/track lower bound cannot improve through
    # another nonnegative pair cost. Verify only its incumbent before
    # evaluating every alternative against all the stationary neighbours.
    if (crossing_cost >= 0) {
      current <- costs[[i]][selected[i]]
      for (j in others) {
        if (!is.finite(current)) break
        current <- current + pair_cost(j, i, selected[j], selected[i])
      }
      current <- current + track_penalty[selected[i]]
      if (is.finite(current) && current <= min(costs[[i]] + track_penalty) + .25) next
    }
    scores <- marginal(i, others) + track_penalty
    a <- which.min(scores)
    if (length(a) && scores[a] + .25 < scores[selected[i]]) selected[i] <- a
  }
  # Try exchanging neighbouring labels across rows when one label's best
  # position is occupied by the other. Bound comparisons by the current cost.
  for (i in seq_len(n - 1L)) {
    j <- i + 1L
    if (pair_cost(i, j, selected[i], selected[j]) < 6) next
    others <- setdiff(seq_len(n), c(i, j))
    left <- marginal(i, others)
    right <- marginal(j, others)
    best <- selected
    best_score <- left[selected[i]] + right[selected[j]] +
      pair_cost(i, j, selected[i], selected[j]) + track_cost(selected)
    # Only these two assignments can change the set of occupied tracks.
    # Score a row of alternative pairs together, retaining the original
    # sequential improvement threshold and stable candidate order.
    fixed <- selected
    fixed[c(i, j)] <- 0L
    occupied_tracks <- used_tracks(fixed)
    for (a in which(is.finite(left) & left + min(right) < best_score)) {
      bs <- which(is.finite(right) & left[a] + right < best_score)
      if (!length(bs)) next
      used <- union(occupied_tracks, tracks[[i]][a])
      used <- used[used > 0L]
      scores <- left[a] + right[bs] + pair_values(i, j, a, bs) +
        with_track(used, tracks[[j]][bs])
      for (k in which(scores + .25 < best_score)) {
        if (scores[k] + .25 < best_score) {
          best[c(i, j)] <- c(a, bs[k])
          best_score <- scores[k]
        }
      }
    }
    selected <- best
  }
  if (beam_width > 0L && length(beam_cost)) {
    total <- sum(vapply(seq_len(n), function(i) costs[[i]][selected[i]], numeric(1))) + track_cost(selected)
    for (i in seq_len(n - 1L)) for (j in seq.int(i + 1L, n))
      total <- total + pair_cost(i, j, selected[i], selected[j])
    if (beam_cost[1L] + .25 < total) selected <- beam[, 1L]
  }
  if (any(selected != 1L)) selected else NULL
}

ggchord_feature_label_lanes <- function(gl, gene_polys, seq_arcs,
                                         units_per_inch = .35,
                                         max_overlaps = Inf,
                                         allow_external = TRUE,
                                         priority_rows = integer()) {
  n <- nrow(gl)
  if (!n) return(list(
    labels = gl, lanes = character(), directions = character(),
    tracks = integer(), draw_segment = logical()
  ))
  polygon_rows <- gene_polys$.component %||% rep("polygon", nrow(gene_polys))
  polygon_rows <- is.na(polygon_rows) | polygon_rows == "polygon"
  polygons <- if (nrow(gene_polys) && any(polygon_rows)) {
    split(gene_polys[polygon_rows, , drop = FALSE],
      gene_polys$group[polygon_rows])
  } else list()
  polygon_bounds <- ggchord_polygon_bounds(polygons)
  sequence_radius <- if (length(seq_arcs)) {
    max(vapply(seq_arcs, function(path) {
      max(sqrt(path$x^2 + path$y^2), na.rm = TRUE)
    }, numeric(1)), na.rm = TRUE)
  } else Inf
  concentric_circle <- FALSE
  if (length(seq_arcs) == 1L && length(unique(gl$seq_id)) == 1L) {
    arc_radius <- sqrt(seq_arcs[[1L]]$x^2 + seq_arcs[[1L]]$y^2)
    concentric_circle <- all(is.finite(arc_radius)) &&
      diff(range(arc_radius)) <= max(mean(arc_radius) * .02, 1e-6)
  }
  if (concentric_circle) gl <- ggchord_prepare_repeat_labels(gl, gene_polys, units_per_inch)
  frame <- ggchord_label_curve_frame(gl, seq_arcs)
  placed <- ggchord_text_boxes(data.frame())
  placed_leaders <- data.frame(x0 = numeric(), y0 = numeric(),
    x1 = numeric(), y1 = numeric())
  selected_routes <- list()
  result <- gl
  mode <- ifelse(gl$feature_label_inside %in% TRUE, "inside", "adjacent")
  tracks <- integer(n)
  feature_tracks <- integer(n)
  moved <- logical(n)
  directions <- character(n)
  all_metrics <- ggchord_text_boxes(
    gl, units_per_inch = units_per_inch, box_padding = 0
  )
  # Derive real annotation tracks from feature-band geometry. A label track is
  # either an inter-band gutter or a shared label-only circle below the deepest
  # feature; individual labels cannot invent arbitrary radial offsets.
  source_bounds <- list()
  if (nrow(gene_polys) && any(polygon_rows)) {
    poly <- gene_polys[polygon_rows, , drop = FALSE]
    poly$.radius <- sqrt(poly$x^2 + poly$y^2)
    source_bounds <- lapply(split(poly, as.character(poly$source_row)),
      function(x) c(min = min(x$.radius), max = max(x$.radius)))
  }
  internal_tracks <- setNames(
    vector("list", length(unique(gl$seq_id))), unique(gl$seq_id)
  )
  feature_track_ids <- setNames(
    vector("list", length(unique(gl$seq_id))), unique(gl$seq_id)
  )
  label_track_ids <- setNames(
    vector("list", length(unique(gl$seq_id))), unique(gl$seq_id)
  )
  feature_bands <- setNames(
    vector("list", length(unique(gl$seq_id))), unique(gl$seq_id)
  )
  for (sid in names(internal_tracks)) {
    if (!concentric_circle) next
    rows <- which(gl$seq_id == sid)
    band_rows <- lapply(sort(unique(gl$lane[rows])), function(lane_value) {
      sources <- unique(as.character(gl$source_row[
        rows[gl$lane[rows] == lane_value]
      ]))
      bounds <- source_bounds[sources]
      bounds <- bounds[vapply(bounds, length, integer(1L)) == 2L]
      if (!length(bounds)) return(NULL)
      values <- do.call(rbind, bounds)
      data.frame(lane = lane_value, min = min(values[, "min"]),
        max = max(values[, "max"]), mid = mean(range(values)))
    })
    band_rows <- band_rows[!vapply(band_rows, is.null, logical(1L))]
    if (!length(band_rows)) next
    bands <- do.call(rbind, band_rows)
    bands <- bands[order(-bands$mid), , drop = FALSE]
    feature_bands[[sid]] <- bands
    gutters <- numeric()
    label_step <- max(.35 * units_per_inch / 25.4,
      max(all_metrics$h[rows], na.rm = TRUE) * 1.05 + .6*units_per_inch/25.4)
    radial_clearance <- max(all_metrics$h[rows], na.rm = TRUE) / 2 +
      .35 * units_per_inch / 25.4
    if (nrow(bands) > 1L) {
      for (j in seq_len(nrow(bands) - 1L)) {
        upper <- bands$min[j] - radial_clearance
        lower <- bands$max[j + 1L] + radial_clearance
        if (upper >= lower) {
          count <- max(1L, floor((upper - lower) / label_step) + 1L)
          # Each corridor owns one or more explicit radii. The label solver
          # chooses among these radii before deriving any angular position.
          gutters <- c(gutters, if (count == 1L) {
            (upper + lower) / 2
          } else seq(upper, lower, length.out = count))
        }
      }
    }
    deepest <- min(bands$min)
    label_only <- deepest - radial_clearance - label_step * 0:9
    label_radii <- unique(c(gutters, label_only[label_only > .22]))
    internal_tracks[[sid]] <- label_radii
    # One physical circular-track index is shared by feature bands and text
    # bands. Track 0 is the sequence backbone; indices increase inward.
    registry <- data.frame(
      kind = c(rep("feature", nrow(bands)), rep("label", length(label_radii))),
      key = c(as.character(bands$lane), as.character(seq_along(label_radii))),
      radius = c(bands$mid, label_radii), stringsAsFactors = FALSE
    )
    registry <- registry[order(-registry$radius, registry$kind), , drop = FALSE]
    registry$track <- seq_len(nrow(registry))
    feature_rows <- registry$kind == "feature"
    label_rows <- registry$kind == "label"
    feature_track_ids[[sid]] <- setNames(
      registry$track[feature_rows], registry$key[feature_rows]
    )
    label_track_ids[[sid]] <- registry$track[label_rows][
      match(as.character(seq_along(label_radii)), registry$key[label_rows])
    ]
  }
  inner_preferences <- if (concentric_circle) {
    ggchord_inner_label_preferences(gl, all_metrics, feature_bands,
      internal_tracks, source_bounds, units_per_inch)
  } else rep(NA_real_, n)
  order_rows <- order(!(gl$feature_label_inside %in% TRUE),
    !(seq_len(n) %in% priority_rows),
    -gl$lane, -all_metrics$w, gl$source_row, seq_len(n))
  if (concentric_circle) {
    # Keep neighbouring sources in circular order; width-first greedy placement
    # let a later source jump past an earlier one and reverse leader order.
    angle <- (atan2(gl$anchor_y, gl$anchor_x) + 2*pi) %% (2*pi)
    sorted <- sort(angle)
    gap <- which.max(diff(c(sorted, sorted[1L] + 2*pi)))
    origin <- sorted[if (gap == length(sorted)) 1L else gap + 1L]
    local_angle <- (angle-origin+2*pi) %% (2*pi)
    order_rows <- order(!(gl$feature_label_inside %in% TRUE),
      !(seq_len(n) %in% priority_rows), -gl$lane, local_angle,
      gl$source_row, seq_len(n))
  }
  order_rows <- order_rows[!is.na(gl$text[order_rows]) & nzchar(gl$text[order_rows])]
  grouped_external <- rep(FALSE, n)
  if (concentric_circle && isTRUE(allow_external)) {
    same_label <- split(seq_len(n), paste(gl$seq_id, gl$lane, gl$text,
      sep = "\r"))
    for (members in same_label) {
      if (length(members) < 4L ||
          any(!is.finite(gl$lane[members]) | gl$lane[members] > 0L) ||
          any(gl$feature_label_inside[members] %in% TRUE) ||
          any(is.na(gl$text[members])) ||
          !nzchar(gl$text[members[1L]])) next
      angles <- sort((atan2(gl$anchor_y[members],
        gl$anchor_x[members]) + 2 * pi) %% (2 * pi))
      angular_span <- 2 * pi - max(diff(c(angles, angles[1L] + 2 * pi)))
      if (is.finite(angular_span) && angular_span < .8) {
        # A compact run of repeated, short features is one visual
        # annotation cluster.  Send the complete run to the shared exterior
        # solver; greedy per-label inner placement gives a half-inside,
        # half-outside ladder even though neither form is readable as a set.
        grouped_external[members] <- TRUE
      }
    }
  }

  for (i in order_rows) {
    outward <- c(frame$outward_x[i], frame$outward_y[i])
    if (any(!is.finite(outward)) || sqrt(sum(outward^2)) < 1e-8) {
      radial <- c(gl$text_x[i], gl$text_y[i])
      radial_length <- sqrt(sum(radial^2))
      outward <- if (radial_length > 1e-8) radial / radial_length else c(0, 1)
    }
    outward <- outward / sqrt(sum(outward^2))
    inward <- -outward
    tangent <- c(-inward[2], inward[1])
    measured <- ggchord_text_boxes(
      gl[i, , drop = FALSE], units_per_inch = units_per_inch,
      box_padding = .25/25.4
    )
    radial_step <- max(.052, measured$h * .82 + .024)
    tangent_step <- max(.040, measured$h * .68)
    starts_inside <- gl$feature_label_inside[i] %in% TRUE
    polar_angle <- atan2(gl$anchor_y[i], gl$anchor_x[i])
    sid_tracks <- internal_tracks[[as.character(gl$seq_id[i])]]
    if (!length(sid_tracks)) sid_tracks <- numeric()
    bounds <- source_bounds[[as.character(gl$source_row[i])]]
    feature_radius <- if (length(bounds) == 2L) mean(bounds) else
      sqrt(gl$anchor_x[i]^2 + gl$anchor_y[i]^2)
    # Labels may use only tracks on the centre-facing side of their own
    # feature. This prevents a lane-2 primer name from climbing back through
    # lane 1 or the backbone while still allowing lane-0 labels to occupy the
    # first real gutter.
    # Keep association local: a few small angular slots on the nearest track
    # are preferable to opening a deep radial ladder, but labels must not drift
    # far enough to look detached from their genomic anchor.
    # Slots beyond four remain emergency fallbacks after nearer radial tracks;
    # they preserve all internal labels in very compact cloning-site clusters
    # without making large angular movement the normal solution.
    # Prefer the nearest band and a small local slot before a much deeper
    # track.  A full radial sweep made empty-looking neighbouring corridors
    # coexist with labels stranded near the centre.
    tangent_candidates <- c(0L, as.vector(rbind(-1:-6, 1:6)))
    if (concentric_circle) {
      track_radii <- sid_tracks
      if (length(bounds) == 2L) {
        track_radii <- track_radii[
          track_radii + measured$h / 2 + .1*units_per_inch/25.4 <= bounds["min"] + 1e-9
        ]
      }
      # Intervening feature bands may be crossed by a short leader drawn
      # below them. Text itself must still clear every foreign polygon.
      track_radii <- unique(track_radii)
      track_radii <- track_radii[order(abs(track_radii - feature_radius),
        -track_radii)]
      candidates <- expand.grid(
        track = seq_along(track_radii), tangent = tangent_candidates
      )
    } else {
      # Curved multi-sequence layouts keep the established local-frame search;
      # origin-centred radii are meaningful only for a circular plasmid map.
      radial_indices <- if (starts_inside) 1:2 else 0:2
      track_radii <- radial_indices
      candidates <- expand.grid(
        track = radial_indices + 1L, tangent = tangent_candidates
      )
    }
    # Compare real radial travel with angular displacement. A free inner
    # track is preferable to pushing a name along a congested outer track.
    # Ordered packing is a candidate, not permission to force a shared radius.
    score <- function(track, tangent) {
      if (!length(track)) return(numeric())
      if (concentric_circle) {
        max(track_radii) - track_radii[track] +
          1.2 * pmax(0, abs(tangent) * tangent_step - measured$h * .25)
      } else (track - 1L) * .92 + abs(tangent) * .74
    }
    candidates$score <- score(candidates$track, candidates$tangent)
    if (concentric_circle && length(track_radii) &&
        is.finite(inner_preferences[i])) {
      shift <- (inner_preferences[i] - polar_angle) *
        track_radii[1L] / tangent_step
      candidates <- rbind(data.frame(track = 1L, tangent = shift,
        score = score(1L, shift)), candidates)
    }
    candidates <- candidates[order(candidates$score,
      abs(candidates$tangent), candidates$tangent < 0), , drop = FALSE]
    if (starts_inside) {
      candidates <- rbind(data.frame(track = 0L, tangent = 0L, score = -1),
        candidates)
    }
    chosen <- NULL
    chosen_box <- NULL
    chosen_track <- 0L
    chosen_radius <- NA_real_
    chosen_leader <- placed_leaders[0, , drop = FALSE]

    # Moving this label changes its anchor and angle, not the type metrics.
    line_metrics <- if (concentric_circle) new.env(parent = emptyenv()) else NULL
    inner_anchor <- NULL
    for (candidate_index in if (grouped_external[i]) integer() else
        seq_len(nrow(candidates))) {
      track_index <- candidates$track[candidate_index]
      tangent_index <- candidates$tangent[candidate_index]
      candidate <- gl[i, , drop = FALSE]
      if (track_index == 0L) {
        candidate$text_x <- gl$text_x[i]
        candidate$text_y <- gl$text_y[i]
      } else if (concentric_circle) {
        target_radius <- track_radii[track_index]
        shifted_angle <- polar_angle +
          tangent_index * tangent_step / max(target_radius, .1)
        candidate$text_x <- target_radius * cos(shifted_angle)
        candidate$text_y <- target_radius * sin(shifted_angle)
        tangent_angle <- shifted_angle * 180 / pi + 90
        upright <- ggchord_normalize_text_orientation(tangent_angle, .5)
        candidate$text_angle <- upright$angle
        candidate$hjust <- .5
        candidate$vjust <- .5
      } else {
        radial_index <- track_index - 1L
        if (starts_inside) {
          base <- max(.045, as.numeric(gl$.feature_width[i] %||% .07))
          candidate$text_x <- gl$anchor_x[i] +
            inward[1] * (base + radial_index * radial_step) +
            tangent[1] * tangent_index * tangent_step
          candidate$text_y <- gl$anchor_y[i] +
            inward[2] * (base + radial_index * radial_step) +
            tangent[2] * tangent_index * tangent_step
        } else {
          candidate$text_x <- gl$text_x[i] +
            inward[1] * radial_index * radial_step +
            tangent[1] * tangent_index * tangent_step
          candidate$text_y <- gl$text_y[i] +
            inward[2] * radial_index * radial_step +
            tangent[2] * tangent_index * tangent_step
        }
      }
      box <- if (concentric_circle) {
        ggchord_arc_text_layout(
          candidate, units_per_inch = units_per_inch, box_padding = .25/25.4,
          line_metrics = line_metrics, boxes_only = TRUE
        )$boxes
      } else ggchord_text_boxes(
        candidate, units_per_inch = units_per_inch, box_padding = .25/25.4
      )
      label_collision <- ggchord_boxes_overlap_any(box, placed)
      if (label_collision) next
      feature_collision <- ggchord_boxes_hit_features(
        box, polygons, source_row = gl$source_row[i],
        allow_own = starts_inside && track_index == 0L, bounds = polygon_bounds
      )
      if (feature_collision) next
      if (concentric_circle && starts_inside && track_index == 0L &&
          !ggchord_feature_contains_label(ggchord_arc_text_layout(candidate,
            units_per_inch = units_per_inch, box_padding = 0, line_metrics = line_metrics, boxes_only = TRUE)$boxes,
            polygons, gl$source_row[i]))
        feature_collision <- TRUE
      corners <- ggchord_boxes_corners(box)
      central_collision <- nrow(corners) > 0L && length(seq_arcs) == 1L &&
        min(sqrt(rowSums(corners^2))) < .20
      backbone_collision <- nrow(corners) > 0L &&
        !(starts_inside && track_index == 0L) &&
        is.finite(sequence_radius) &&
        max(sqrt(rowSums(corners^2))) > sequence_radius - .018
      if (label_collision || feature_collision || central_collision || backbone_collision) next
      leader <- placed_leaders[0, , drop = FALSE]
      leader_collision <- FALSE
      if (concentric_circle) {
        if (track_index > 0L) {
          # The source-angle ray is the same for every text position.
          # Intersect its contour only when a candidate needs a leader.
          if (is.null(inner_anchor)) {
            attached <- ggchord_feature_label_attachment(candidate, polygons, FALSE, units_per_inch)
            inner_anchor <- c(attached$anchor_x, attached$anchor_y)
          }
          candidate$anchor_x <- inner_anchor[1L]
          candidate$anchor_y <- inner_anchor[2L]
          leader <- ggchord_inner_label_leader(candidate, box, units_per_inch)
        }
        leader_collision <- ggchord_inner_leader_hits(leader, placed) ||
          ggchord_inner_leader_hits(placed_leaders, box) ||
          ggchord_inner_leaders_cross(leader, placed_leaders)
      }
      if (!label_collision && !feature_collision && !central_collision &&
          !backbone_collision && !leader_collision) {
        chosen <- candidate
        chosen_box <- box
        chosen_leader <- leader
        chosen_track <- track_index
        chosen_radius <- if (concentric_circle && track_index > 0L) {
          target_radius
        } else feature_radius
        break
      }
    }
    if (is.null(chosen) && grouped_external[i]) {
      candidate <- gl[i, , drop = FALSE]
      candidate <- ggchord_feature_label_attachment(candidate, polygons, TRUE, units_per_inch)
      candidate$text_x <- frame$curve_x[i] + outward[1] *
        max(.09, measured$h * 1.5)
      candidate$text_y <- frame$curve_y[i] + outward[2] *
        max(.09, measured$h * 1.5)
      candidate$text_angle <- 0
      candidate$hjust <- if (candidate$text_x >= 0) 0 else 1
      candidate$vjust <- .5
      box <- ggchord_text_boxes(candidate,
        units_per_inch = units_per_inch, box_padding = .25/25.4)
      leader <- ggchord_inner_label_leader(candidate, box,
        units_per_inch, exterior_radius = sequence_radius + .055)
      if (!ggchord_inner_leader_hits(leader, placed) &&
          !ggchord_inner_leader_hits(placed_leaders, box) &&
          !ggchord_inner_leaders_cross(leader, placed_leaders)) {
        chosen <- candidate
        chosen_box <- box
        chosen_leader <- leader
        chosen_track <- -1L
      }
    }
    if (is.null(chosen) && isTRUE(allow_external)) {
      for (external_index in 1:5) {
        candidate <- gl[i, , drop = FALSE]
        if (concentric_circle) candidate <- ggchord_feature_label_attachment(
          candidate, polygons, TRUE, units_per_inch)
        external_gap <- max(.035, measured$h * .58)
        candidate$text_x <- frame$curve_x[i] + outward[1] *
          (external_gap + external_index * radial_step)
        candidate$text_y <- frame$curve_y[i] + outward[2] *
          (external_gap + external_index * radial_step)
        candidate$text_angle <- 0
        candidate$hjust <- if (candidate$text_x >= 0) 0 else 1
        candidate$vjust <- .5
        box <- ggchord_text_boxes(candidate, units_per_inch = units_per_inch,
          box_padding = .25/25.4)
        label_collision <- nrow(placed) &&
          any(ggchord_oriented_box_overlaps(box, placed))
        feature_collision <- ggchord_label_hits_features(
          box, polygons, source_row = gl$source_row[i], allow_own = FALSE
        )
        leader <- if (concentric_circle) ggchord_inner_label_leader(
          candidate, box, units_per_inch,
          exterior_radius = sequence_radius + .055
        ) else placed_leaders[0, , drop = FALSE]
        leader_collision <- concentric_circle && (
          ggchord_inner_leader_hits(leader, placed) ||
          ggchord_inner_leader_hits(placed_leaders, box) ||
          ggchord_inner_leaders_cross(leader, placed_leaders))
        if (!label_collision && !feature_collision && !leader_collision) {
          chosen <- candidate
          chosen_box <- box
          chosen_leader <- leader
          chosen_track <- -external_index
          break
        }
      }
    }
    if (is.null(chosen) && concentric_circle && isTRUE(allow_external)) {
      # The shared perimeter owns outer-space feasibility. A failed local
      # corridor must become a candidate, not disappear before coordination.
      chosen <- gl[i, , drop=FALSE]
      chosen <- ggchord_feature_label_attachment(chosen, polygons, TRUE, units_per_inch)
      chosen$text_x <- frame$curve_x[i] + outward[1] * .15
      chosen$text_y <- frame$curve_y[i] + outward[2] * .15
      chosen$text_angle <- 0; chosen$hjust <- .5; chosen$vjust <- .5
      chosen_box <- ggchord_text_boxes(chosen,units_per_inch=units_per_inch,box_padding=.04)
      chosen_leader <- ggchord_inner_label_leader(chosen,chosen_box,units_per_inch,
        exterior_radius=sequence_radius+.055)
      chosen_track <- -1L
    }
    if (is.null(chosen)) {
      chosen <- gl[i, , drop = FALSE]
      chosen_box <- ggchord_text_boxes(data.frame())
      chosen$text <- NA_character_
    }
    result$text_x[i] <- chosen$text_x
    result$text_y[i] <- chosen$text_y
    result$text[i] <- chosen$text
    result$text_angle[i] <- chosen$text_angle
    result$hjust[i] <- chosen$hjust
    result$vjust[i] <- chosen$vjust
    result$anchor_x[i] <- chosen$anchor_x
    result$anchor_y[i] <- chosen$anchor_y
    placed <- rbind(placed, chosen_box)
    placed_leaders <- rbind(placed_leaders, chosen_leader)
    if (chosen_track >= 0L && nrow(chosen_leader)) {
      chosen_leader$group <- i
      selected_routes[[length(selected_routes)+1L]] <- chosen_leader
    }
    displacement <- sqrt(
      (result$text_x[i] - gl$text_x[i])^2 +
      (result$text_y[i] - gl$text_y[i])^2
    )
    if (chosen_track < 0L) {
      mode[i] <- "external"
    } else if (starts_inside && chosen_track == 0L) {
      mode[i] <- "inside"
    } else {
      mode[i] <- "adjacent"
    }
    sid <- as.character(gl$seq_id[i])
    source_feature_track <- unname(
      feature_track_ids[[sid]][as.character(gl$lane[i])]
    )
    if (!length(source_feature_track) || !is.finite(source_feature_track)) {
      source_feature_track <- as.integer(gl$lane[i]) + 1L
    }
    tracks[i] <- if (chosen_track < 0L) {
      abs(chosen_track) + length(sid_tracks) + 1L
    } else if (chosen_track == 0L) {
      source_feature_track
    } else if (concentric_circle) {
      label_track_ids[[sid]][match(chosen_radius, sid_tracks)]
    } else {
      chosen_track
    }
    feature_tracks[i] <- source_feature_track
    label_corners <- ggchord_boxes_corners(chosen_box)
    label_outer_radius <- if (nrow(label_corners)) {
      max(sqrt(rowSums(label_corners^2)))
    } else sqrt(result$text_x[i]^2 + result$text_y[i]^2)
    radial_gap <- if (length(bounds) == 2L) {
      as.numeric(bounds["min"]) - label_outer_radius
    } else displacement
    moved[i] <- identical(mode[i], "external") ||
      (identical(mode[i], "adjacent") &&
        (if (concentric_circle) {
          tracks[i] > feature_tracks[i] + 1L ||
            ggchord_feature_label_shifted(chosen, measured$h)
        } else {
          radial_gap >= .012 ||
            displacement >= max(.05, measured$h * 1.2)
        }))
    if (starts_inside && mode[i] != "inside" && "feature_label_colour" %in% names(result))
      result$feature_label_colour[i] <- "#202020"
    delta <- c(result$text_x[i] - gl$anchor_x[i],
      result$text_y[i] - gl$anchor_y[i])
    directions[i] <- if (abs(delta[1]) >= abs(delta[2])) {
      if (delta[1] < 0) "left" else "right"
    } else if (delta[2] < 0) "bottom" else "top"
  }
  result$feature_label_mode <- mode
  result$feature_track <- feature_tracks
  result$outer_cluster_key <- ifelse(grouped_external,
    paste(result$seq_id, result$lane, result$text, sep = "\r"),
    NA_character_)
  layout <- list(
    labels = result,
    lanes = paste(result$seq_id, mode, tracks, sep = "\r"),
    directions = directions, tracks = tracks, draw_segment = moved
  )
  layout$leader_segments <- ggchord_rbind_fill(selected_routes) %||% data.frame()
  if (concentric_circle && !length(priority_rows)) {
    visible <- !is.na(result$text) & nzchar(result$text)
    hidden <- which(!visible & !is.na(gl$text) & nzchar(gl$text))
    if (length(hidden)) {
      # A long word placed early can exhaust a short neighbour's legal
      # corridor even when the whole local cluster has a feasible solution.
      # Give only the unsuccessful tasks one earlier turn, preserving every
      # glyph and route constraint. Accept that bounded retry only if it adds
      # readable labels without sacrificing any label already shown.
      retry <- ggchord_feature_label_lanes(gl, gene_polys, seq_arcs,
        units_per_inch = units_per_inch, max_overlaps = max_overlaps,
        allow_external = allow_external, priority_rows = hidden)
      retry_visible <- !is.na(retry$labels$text) & nzchar(retry$labels$text)
      if (all(retry_visible[visible]) && sum(retry_visible) > sum(visible)) {
        layout <- retry
      } else if (length(hidden) > 1L) {
        # A whole unsuccessful run can compete with itself. Try a bounded
        # number of single-task turns, in stable source order, and stop at the
        # first solution that retains every previously readable label.
        alternatives <- hidden[order(gl$source_row[hidden], hidden)]
        for (row in head(alternatives, 5L)) {
          retry <- ggchord_feature_label_lanes(gl, gene_polys, seq_arcs,
            units_per_inch = units_per_inch, max_overlaps = max_overlaps,
            allow_external = allow_external, priority_rows = row)
          retry_visible <- !is.na(retry$labels$text) & nzchar(retry$labels$text)
          if (all(retry_visible[visible]) &&
              sum(retry_visible) > sum(visible)) {
            layout <- retry
            break
          }
        }
      }
    }
  }
  if (concentric_circle && isTRUE(allow_external) && !length(priority_rows)) {
    # An accepted exterior fallback is still a poor outcome for an inner
    # source. Give those tasks one coordinated earlier turn, retaining every
    # already visible source. Do not recursively search drawing orders.
    inner_external <- function(x) which(x$labels$lane > 0L &
      x$labels$feature_label_mode %in% "external" &
      !is.na(x$labels$text) & nzchar(x$labels$text))
    targets <- inner_external(layout)
    if (length(targets)) {
      trial <- ggchord_feature_label_lanes(gl, gene_polys, seq_arcs,
        units_per_inch = units_per_inch, max_overlaps = max_overlaps,
        allow_external = allow_external, priority_rows = targets)
      visible <- !is.na(layout$labels$text) & nzchar(layout$labels$text)
      trial_visible <- !is.na(trial$labels$text) & nzchar(trial$labels$text)
      if (all(trial_visible[visible]) &&
          length(inner_external(trial)) < length(targets)) layout <- trial
    }
  }
  layout
}

ggchord_uncross_labels <- function(gl, lanes = NULL, max_swaps = NULL,
                                   endpoint_fun = NULL) {
  n <- nrow(gl)
  if (n < 2) return(list(labels = gl, swaps = 0L))
  if (is.null(lanes)) lanes <- gl$seq_id %||% rep("all", n)
  if (length(lanes) != n) {
    ggchord_stop("lanes must have one value per gene label")
  }

  active <- !is.na(gl$text) & nzchar(gl$text)
  lane_rows <- split(which(active), as.character(lanes[active]), drop = TRUE)
  total_swaps <- 0L

  for (rows in lane_rows) {
    nr <- length(rows)
    if (nr < 2) next
    swap_limit <- max_swaps %||% max(100L, 4L * nr^2)
    changed <- TRUE
    lane_swaps <- 0L

    while (changed && lane_swaps < swap_limit) {
      changed <- FALSE
      endpoints <- if (is.null(endpoint_fun)) {
        data.frame(x = gl$text_x, y = gl$text_y)
      } else {
        endpoint_fun(gl)
      }
      for (ii in seq_len(nr - 1L)) {
        for (jj in (ii + 1L):nr) {
          i <- rows[ii]
          j <- rows[jj]
          crossed <- ggchord_segments_cross(
            gl$anchor_x[i], gl$anchor_y[i], endpoints$x[i], endpoints$y[i],
            gl$anchor_x[j], gl$anchor_y[j], endpoints$x[j], endpoints$y[j]
          )
          if (!crossed) next

          if (is.null(endpoint_fun)) {
            candidate_x_i <- gl$text_x[j]
            candidate_y_i <- gl$text_y[j]
            candidate_x_j <- gl$text_x[i]
            candidate_y_j <- gl$text_y[i]
            candidate_endpoints <- NULL
          } else {
            candidate <- gl
            candidate$text_x[c(i, j)] <- gl$text_x[c(j, i)]
            candidate$text_y[c(i, j)] <- gl$text_y[c(j, i)]
            candidate_endpoints <- endpoint_fun(candidate)
          }
          old_length <- sqrt((endpoints$x[i] - gl$anchor_x[i])^2 +
                               (endpoints$y[i] - gl$anchor_y[i])^2) +
            sqrt((endpoints$x[j] - gl$anchor_x[j])^2 +
                   (endpoints$y[j] - gl$anchor_y[j])^2)
          new_length <- if (is.null(endpoint_fun)) {
            sqrt((candidate_x_i - gl$anchor_x[i])^2 +
                   (candidate_y_i - gl$anchor_y[i])^2) +
              sqrt((candidate_x_j - gl$anchor_x[j])^2 +
                     (candidate_y_j - gl$anchor_y[j])^2)
          } else {
            sqrt((candidate_endpoints$x[i] - gl$anchor_x[i])^2 +
                   (candidate_endpoints$y[i] - gl$anchor_y[i])^2) +
              sqrt((candidate_endpoints$x[j] - gl$anchor_x[j])^2 +
                     (candidate_endpoints$y[j] - gl$anchor_y[j])^2)
          }
          if (new_length >= old_length - 1e-10) next

          if (is.null(endpoint_fun)) {
            gl$text_x[c(i, j)] <- c(candidate_x_i, candidate_x_j)
            gl$text_y[c(i, j)] <- c(candidate_y_i, candidate_y_j)
          } else {
            gl <- candidate
          }
          lane_swaps <- lane_swaps + 1L
          total_swaps <- total_swaps + 1L
          changed <- TRUE
          break
        }
        if (changed) break
      }
    }
  }

  list(labels = gl, swaps = total_swaps)
}

ggchord_elbow_bends <- function(gl, text_widths, text_heights = NULL,
                                directions = NULL) {
  n <- nrow(gl)
  if (n == 0) return(data.frame(x = numeric(0), y = numeric(0)))
  if (is.null(text_heights)) text_heights <- text_widths
  if (is.null(directions)) {
    directions <- ifelse(gl$hjust < 0.5, "right", "left")
  }
  horiz <- abs(gl$text_x - gl$anchor_x)
  vert <- abs(gl$text_y - gl$anchor_y)
  horizontal_stub <- directions %in% c("left", "right")
  span <- ifelse(horizontal_stub, horiz, vert)
  extent <- ifelse(horizontal_stub, text_widths, text_heights)
  stub_len <- pmin(pmax(0.02, 0.3 * span), pmax(0.3 * extent, 0.04))

  bx <- gl$text_x
  by <- gl$text_y
  left <- directions == "left"
  right <- directions == "right"
  bottom <- directions == "bottom"
  top <- directions == "top"
  bx[left] <- pmin(gl$text_x[left] + stub_len[left], gl$anchor_x[left])
  bx[right] <- pmax(gl$text_x[right] - stub_len[right], gl$anchor_x[right])
  by[bottom] <- pmin(gl$text_y[bottom] + stub_len[bottom], gl$anchor_y[bottom])
  by[top] <- pmax(gl$text_y[top] - stub_len[top], gl$anchor_y[top])
  data.frame(x = bx, y = by)
}

ggchord_label_curve_frame <- function(gl, seq_arcs) {
  n <- nrow(gl)
  frame <- data.frame(
    curve_x = numeric(n), curve_y = numeric(n),
    outward_x = numeric(n), outward_y = numeric(n),
    signed_distance = numeric(n),
    curve_index = integer(n)
  )
  if (n == 0) return(frame)

  arc_ids <- vapply(seq_arcs, function(a) {
    if (nrow(a) == 0) "" else as.character(unique(a$seq_id)[1])
  }, character(1))

  for (sid in unique(gl$seq_id)) {
    rows <- which(gl$seq_id == sid)
    arc_pos <- match(sid, arc_ids)
    if (is.na(arc_pos) || nrow(seq_arcs[[arc_pos]]) < 2) next
    arc <- seq_arcs[[arc_pos]]

    for (i in rows) {
      # Locate the label by its fixed gene anchor, not by the repelled text.
      # This prevents a far-moving label from snapping to another part of a
      # highly curved sequence path.
      d2 <- (arc$x - gl$anchor_x[i])^2 + (arc$y - gl$anchor_y[i])^2
      k <- which.min(d2)
      k0 <- max(1L, k - 1L)
      k1 <- min(nrow(arc), k + 1L)
      tx <- arc$x[k1] - arc$x[k0]
      ty <- arc$y[k1] - arc$y[k0]
      tangent_length <- sqrt(tx^2 + ty^2)
      if (!is.finite(tangent_length) || tangent_length < 1e-12) next

      # Reference paths follow increasing genomic angle. Their right normal
      # is the outside track, including concave curves and paths crossing the
      # origin; an origin-dot-product test would flip sides mid-sequence.
      path_direction <- attr(arc, "ggchord_path_direction") %||% 1
      nx <- path_direction * ty / tangent_length
      ny <- -path_direction * tx / tangent_length
      frame$curve_x[i] <- arc$x[k]
      frame$curve_y[i] <- arc$y[k]
      frame$outward_x[i] <- nx
      frame$outward_y[i] <- ny
      frame$curve_index[i] <- k
      frame$signed_distance[i] <-
        (gl$text_x[i] - arc$x[k]) * nx +
        (gl$text_y[i] - arc$y[k]) * ny
    }
  }
  frame
}

# Pack one-dimensional label anchors while preserving their gene order.
ggchord_pack_label_axis <- function(preferred, order_value,
                                    before, after, gap = 0) {
  n <- length(preferred)
  if (n < 2) return(preferred)
  ord <- order(order_value, seq_len(n))
  position <- preferred[ord]
  before <- before[ord]
  after <- after[ord]

  # A forward pass creates the minimum legal spacing. Translating the whole
  # lane afterwards is the least-squares fit back to the preferred positions
  # and does not change any of those spacings.
  for (i in 2:n) {
    position[i] <- max(
      position[i], position[i - 1L] + after[i - 1L] + before[i] + gap
    )
  }
  position <- position + mean(preferred[ord] - position)
  out <- numeric(n)
  out[ord] <- position
  out
}

# Put horizontal labels on compact cardinal lanes around their own sequence.
# Shared left/right columns used by the auto layout.
ggchord_side_label_columns <- function(gl, seq_arcs,
                                        side = "outside",
                                        units_per_inch = 0.35,
                                        box_padding = 0.25,
                                        point_padding = 0.1,
                                        repel_boxes = NULL,
                                        max_iter = 100, directions = NULL) {
  n <- nrow(gl)
  if (n == 0) return(list(labels = gl, lanes = character(0)))

  active <- !is.na(gl$text) & nzchar(gl$text)
  source_frame <- ggchord_label_curve_frame(gl, seq_arcs)
  anchor_labels <- gl
  anchor_labels$text_x <- anchor_labels$anchor_x
  anchor_labels$text_y <- anchor_labels$anchor_y
  anchor_frame <- ggchord_label_curve_frame(anchor_labels, seq_arcs)
  side_sign <- if (identical(side, "outside")) {
    rep(1, n)
  } else if (identical(side, "inside")) {
    rep(-1, n)
  } else {
    ifelse(source_frame$signed_distance < 0, -1, 1)
  }
  side_sign[!is.finite(side_sign)] <- 1
  desired_x <- side_sign * anchor_frame$outward_x
  desired_y <- side_sign * anchor_frame$outward_y
  # Give every sequence-side group one primary cardinal rail. This keeps the
  # labels belonging to one sequence visually close and prevents neighbouring
  # sequences from competing for the same corners. Parallel rows absorb genuine
  # congestion without treating unused sides as a target to distribute toward.
  if (is.null(directions)) directions <- ifelse(desired_x < 0, "left", "right")
  directions[!active] <- NA_character_
  base_lanes <- paste(gl$seq_id, directions, sep = "\r")

  gl$text_angle[active] <- 0
  gl$hjust[active] <- c(left = 1, right = 0, top = 0.5, bottom = 0.5)[
    directions[active]
  ]
  gl$vjust[active] <- c(left = 0.5, right = 0.5, top = 0, bottom = 1)[
    directions[active]
  ]
  axis_gap <- max(0.02, 0.025 * units_per_inch)
  base_lane_rows <- split(which(active), base_lanes[active], drop = TRUE)
  rail_gap <- point_padding + box_padding * units_per_inch +
    max(0.04, 0.04 * units_per_inch)
  lanes <- base_lanes
  tracks <- rep(NA_integer_, n)

  # All labels assigned to the same side share one compact vertical column.
  # Packing from feature anchors, rather than previous-pass label positions,
  # avoids layout feedback, preserves their global vertical order and prevents
  # two sequence-specific columns from sending leaders across one another.
  vertical_rows_all <- which(active & directions %in% c("left", "right"))
  vertical_groups <- split(
    vertical_rows_all, directions[vertical_rows_all], drop = TRUE
  )
  template_boxes <- ggchord_text_boxes(
    gl, units_per_inch = units_per_inch, box_padding = box_padding
  )
  for (rows in vertical_groups) {
    direction <- directions[rows[1]]
    before <- template_boxes$y[rows] - template_boxes$ymin[rows]
    after <- template_boxes$ymax[rows] - template_boxes$y[rows]
    gl$text_y[rows] <- ggchord_pack_label_axis(
      gl$anchor_y[rows], gl$anchor_y[rows], before, after, gap = axis_gap
    )
    gl$text_x[rows] <- if (direction == "left") {
      min(anchor_frame$curve_x[rows]) - rail_gap
    } else {
      max(anchor_frame$curve_x[rows]) + rail_gap
    }
    tracks[rows] <- 1L
    lanes[rows] <- direction
  }

  # A shared side column must also use a shared endpoint order. Curved and
  # rotated sequences can place two feature anchors in an order that differs
  # from their first packed label positions even when those positions do not
  # overlap. Swap only crossing endpoints, then repack the resulting slots for
  # their actual text heights. Repeating this small 2-opt pass produces a
  # deterministic, compact column whose direct leaders do not cross.
  if (length(vertical_rows_all) > 1L) {
    for (pass in seq_len(8L)) {
      candidate <- gl[vertical_rows_all, , drop = FALSE]
      uncrossed <- ggchord_uncross_labels(
        candidate, lanes = directions[vertical_rows_all]
      )
      if (uncrossed$swaps == 0L) break
      candidate <- uncrossed$labels
      candidate_boxes <- ggchord_text_boxes(
        candidate, units_per_inch = units_per_inch,
        box_padding = box_padding
      )
      candidate_groups <- split(
        seq_along(vertical_rows_all),
        directions[vertical_rows_all], drop = TRUE
      )
      for (local_rows in candidate_groups) {
        before <- candidate_boxes$y[local_rows] -
          candidate_boxes$ymin[local_rows]
        after <- candidate_boxes$ymax[local_rows] -
          candidate_boxes$y[local_rows]
        candidate$text_y[local_rows] <- ggchord_pack_label_axis(
          candidate$text_y[local_rows], candidate$text_y[local_rows],
          before, after, gap = axis_gap
        )
      }
      gl$text_x[vertical_rows_all] <- candidate$text_x
      gl$text_y[vertical_rows_all] <- candidate$text_y
    }
  }

  move_lane_outward <- function(rows, amount) {
    if (!is.finite(amount) || amount <= 0) return()
    direction <- directions[rows[1]]
    if (direction == "left") gl$text_x[rows] <<- gl$text_x[rows] - amount
    if (direction == "right") gl$text_x[rows] <<- gl$text_x[rows] + amount
    if (direction == "bottom") gl$text_y[rows] <<- gl$text_y[rows] - amount
    if (direction == "top") gl$text_y[rows] <<- gl$text_y[rows] + amount
  }

  ensure_vertical_side <- function() {
    for (rows in vertical_groups) {
      direction <- directions[rows[1]]
      dx <- gl$text_x[rows] - anchor_frame$curve_x[rows]
      dy <- gl$text_y[rows] - anchor_frame$curve_y[rows]
      signed <- side_sign[rows] *
        (dx * anchor_frame$outward_x[rows] +
           dy * anchor_frame$outward_y[rows])
      projection <- switch(
        direction,
        left = -side_sign[rows] * anchor_frame$outward_x[rows],
        right = side_sign[rows] * anchor_frame$outward_x[rows],
        bottom = -side_sign[rows] * anchor_frame$outward_y[rows],
        top = side_sign[rows] * anchor_frame$outward_y[rows]
      )
      usable <- is.finite(projection) & projection > 0.25
      if (!any(usable)) next
      target <- max(0.015, 0.025 * units_per_inch)
      amount <- max((target - signed[usable]) / projection[usable], 0)
      # The rail coordinates already place it beyond the relevant curve
      # extreme. This cap is only a local-side correction, never a second
      # layout offset.
      move_lane_outward(rows, min(amount, rail_gap))
    }
  }
  ensure_vertical_side()

  # Sequence and axis text are fixed obstacles. Resolve those conflicts by
  # moving the complete rail outwards, which preserves its alignment and the
  # order of every leader instead of pushing individual labels off the rail.
  if (!is.null(repel_boxes) && nrow(repel_boxes) > 0) {
    for (pass in seq_len(8)) {
      moved <- FALSE
      boxes <- ggchord_text_boxes(
        gl, units_per_inch = units_per_inch, box_padding = 0
      )
      for (rows in vertical_groups) {
        overlap_x <- outer(
          boxes$xmin[rows], repel_boxes$xmax,
          function(a, b) a < b - 1e-7
        ) & outer(
          boxes$xmax[rows], repel_boxes$xmin,
          function(a, b) a > b + 1e-7
        )
        overlap_y <- outer(
          boxes$ymin[rows], repel_boxes$ymax,
          function(a, b) a < b - 1e-7
        ) & outer(
          boxes$ymax[rows], repel_boxes$ymin,
          function(a, b) a > b + 1e-7
        )
        hits <- which(overlap_x & overlap_y, arr.ind = TRUE)
        if (nrow(hits) == 0) next
        direction <- directions[rows[1]]
        amount <- switch(
          direction,
          left = max(boxes$xmax[rows[hits[, 1]]] -
                       repel_boxes$xmin[hits[, 2]] + axis_gap),
          right = max(repel_boxes$xmax[hits[, 2]] -
                        boxes$xmin[rows[hits[, 1]]] + axis_gap),
          bottom = max(boxes$ymax[rows[hits[, 1]]] -
                         repel_boxes$ymin[hits[, 2]] + axis_gap),
          top = max(repel_boxes$ymax[hits[, 2]] -
                      boxes$ymin[rows[hits[, 1]]] + axis_gap)
        )
        move_lane_outward(rows, amount)
        moved <- TRUE
      }
      if (!moved) break
    }
  }
  ensure_vertical_side()


  list(
    labels = gl,
    lanes = lanes,
    directions = directions,
    tracks = tracks
  )
}

# Put labels on the nearest collision-free local offset track. Unlike a
# radius-from-origin layout, every candidate position is measured from the
# actual sequence curve and its local outward normal, so straight, strongly
# curved and differently sized sequences use the same algorithm.
ggchord_offset_label_tracks <- function(gl, seq_arcs,
                                        side = "outside",
                                        orientation = c("horizontal", "arc"),
                                        units_per_inch = 0.35,
                                        box_padding = 0.18,
                                        point_padding = 0.08,
                                        repel_boxes = NULL) {
  orientation <- ggchord_match_arg(orientation)
  n <- nrow(gl)
  if (n == 0) {
    return(list(labels = gl, lanes = character(0),
                directions = character(0), tracks = integer(0),
                draw_segment = logical(0)))
  }

  active <- !is.na(gl$text) & nzchar(gl$text)
  source_frame <- ggchord_label_curve_frame(gl, seq_arcs)
  anchor_labels <- gl
  anchor_labels$text_x <- anchor_labels$anchor_x
  anchor_labels$text_y <- anchor_labels$anchor_y
  frame <- ggchord_label_curve_frame(anchor_labels, seq_arcs)
  side_sign <- if (identical(side, "outside")) {
    rep(1, n)
  } else if (identical(side, "inside")) {
    rep(-1, n)
  } else {
    ifelse(source_frame$signed_distance < 0, -1, 1)
  }
  side_sign[!is.finite(side_sign)] <- 1
  normal_x <- side_sign * frame$outward_x
  normal_y <- side_sign * frame$outward_y
  directions <- ifelse(
    abs(normal_x) >= abs(normal_y),
    ifelse(normal_x < 0, "left", "right"),
    ifelse(normal_y < 0, "bottom", "top")
  )

  if (identical(orientation, "horizontal")) {
    gl$text_angle[active] <- 0
    gl$hjust[active] <- c(left = 1, right = 0, top = 0.5, bottom = 0.5)[
      directions[active]
    ]
    gl$vjust[active] <- c(left = 0.5, right = 0.5, top = 0, bottom = 1)[
      directions[active]
    ]
  } else {
    tangent_x <- -frame$outward_y
    tangent_y <- frame$outward_x
    angle <- (atan2(tangent_y, tangent_x) * 180 / pi + 360) %% 360
    upside_down <- angle > 90 & angle < 270
    angle[upside_down] <- (angle[upside_down] + 180) %% 360
    gl$text_angle[active] <- angle[active]
    gl$hjust[active] <- 0.5
    gl$vjust[active] <- 0.5
  }

  # Measure the anchor-relative box offset once. The innermost edge of every
  # first-track label is then placed at the same visual clearance from its
  # own sequence curve, even when text justification differs by quadrant.
  gl$text_x <- frame$curve_x
  gl$text_y <- frame$curve_y
  templates <- ggchord_text_boxes(
    gl, units_per_inch = units_per_inch, box_padding = box_padding
  )
  centre_offset <-
    (templates$cx - templates$x) * normal_x +
    (templates$cy - templates$y) * normal_y
  text_angle <- gl$text_angle * pi / 180
  text_x_axis_x <- cos(text_angle)
  text_x_axis_y <- sin(text_angle)
  text_y_axis_x <- -sin(text_angle)
  text_y_axis_y <- cos(text_angle)
  # Project the oriented rectangle itself, not its axis-aligned bounding box.
  # Projecting the latter makes a long tangent-aligned arc label look long in
  # the normal direction as well and can push it several unnecessary tracks
  # away from the sequence.
  normal_extent <-
    templates$w * abs(text_x_axis_x * normal_x +
                        text_x_axis_y * normal_y) / 2 +
    templates$h * abs(text_y_axis_x * normal_x +
                        text_y_axis_y * normal_y) / 2 +
    box_padding * units_per_inch
  clearance <- point_padding + max(0.035, 0.04 * units_per_inch)
  base_distance <- pmax(
    clearance - centre_offset + normal_extent,
    clearance
  )

  base_lanes <- paste(gl$seq_id, side_sign, sep = "\r")
  lane_rows <- split(which(active), base_lanes[active], drop = TRUE)
  tracks <- rep(NA_integer_, n)
  placed_boxes <- NULL
  axis_gap <- max(0.015, 0.02 * units_per_inch)

  overlaps_boxes <- function(candidate, other) {
    any(ggchord_oriented_box_overlaps(candidate, other))
  }

  for (rows in lane_rows) {
    rows <- rows[order(frame$curve_index[rows], rows)]
    lane_step <- max(
      2 * normal_extent[rows] + axis_gap,
      0.08 + 0.08 * units_per_inch,
      na.rm = TRUE
    )
    for (i in rows) {
      selected <- FALSE
      # At most one new track per active label is needed when boxes are
      # finite, with a small reserve for fixed sequence/axis obstacles.
      for (track in seq_len(length(rows) + 8L)) {
        distance <- base_distance[i] + (track - 1L) * lane_step
        # Keep the text centre on its feature's local normal. Tangential
        # nudging can reverse two neighbouring labels and consequently make
        # their leaders cross, even when both text boxes remain disjoint.
        candidate_label <- gl[i, , drop = FALSE]
        candidate_label$text_x <- frame$curve_x[i] + normal_x[i] * distance
        candidate_label$text_y <- frame$curve_y[i] + normal_y[i] * distance
        candidate_box <- ggchord_text_boxes(
          candidate_label,
          units_per_inch = units_per_inch,
          box_padding = box_padding
        )
        if (!overlaps_boxes(candidate_box, placed_boxes) &&
            !overlaps_boxes(candidate_box, repel_boxes)) {
          gl$text_x[i] <- candidate_label$text_x
          gl$text_y[i] <- candidate_label$text_y
          tracks[i] <- track
          placed_boxes <- rbind(placed_boxes, candidate_box)
          selected <- TRUE
        }
        if (selected) break
      }
      if (!selected) {
        track <- length(rows) + 9L
        distance <- base_distance[i] + (track - 1L) * lane_step
        gl$text_x[i] <- frame$curve_x[i] + normal_x[i] * distance
        gl$text_y[i] <- frame$curve_y[i] + normal_y[i] * distance
        tracks[i] <- track
        placed_boxes <- rbind(
          placed_boxes,
          ggchord_text_boxes(
            gl[i, , drop = FALSE], units_per_inch = units_per_inch,
            box_padding = box_padding
          )
        )
      }
    }
  }

  lanes <- paste(base_lanes, tracks, sep = "\r")
  draw_segment <- active
  if (identical(orientation, "arc")) {
    draw_segment <- active & !is.na(tracks) & tracks > 1L
  }
  list(
    labels = gl,
    lanes = lanes,
    directions = directions,
    tracks = tracks,
    draw_segment = draw_segment
  )
}

# Hide only labels that remain conflicted after a deterministic layout. The
# default max_overlaps = Inf therefore retains every label, while a finite
# value behaves as a final decluttering threshold without influencing any
# successfully placed label coordinates.
ggchord_hide_conflicted_labels <- function(gl, max_overlaps = Inf,
                                            units_per_inch = 0.35,
                                            repel_boxes = NULL) {
  if (!is.finite(max_overlaps) || nrow(gl) == 0) return(gl)
  counts <- ggchord_label_conflict_counts(
    gl, units_per_inch = units_per_inch, repel_boxes = repel_boxes
  )
  gl$text[counts > max_overlaps] <- NA_character_
  gl
}

ggchord_label_box_conflicts <- function(gl, units_per_inch = 0.35,
                                        box_padding = 0.25,
                                        repel_boxes = NULL,
                                        tol = 1e-7) {
  active <- !is.na(gl$text) & nzchar(gl$text)
  gl <- gl[active, , drop = FALSE]
  n <- nrow(gl)
  if (n == 0) return(FALSE)

  boxes <- ggchord_text_boxes(
    gl, units_per_inch = units_per_inch, box_padding = box_padding
  )
  if (n > 1) {
    dx <- abs(outer(boxes$cx, boxes$cx, "-"))
    dy <- abs(outer(boxes$cy, boxes$cy, "-"))
    overlap <- upper.tri(dx) &
      dx < outer(boxes$bw, boxes$bw, "+") / 2 - tol &
      dy < outer(boxes$bh, boxes$bh, "+") / 2 - tol
    if (any(overlap)) return(TRUE)
  }

  if (!is.null(repel_boxes) && nrow(repel_boxes) > 0) {
    overlap_x <- outer(boxes$xmin, repel_boxes$xmax, function(a, b) a < b - tol) &
      outer(boxes$xmax, repel_boxes$xmin, function(a, b) a > b + tol)
    overlap_y <- outer(boxes$ymin, repel_boxes$ymax, function(a, b) a < b - tol) &
      outer(boxes$ymax, repel_boxes$ymin, function(a, b) a > b + tol)
    if (any(overlap_x & overlap_y)) return(TRUE)
  }

  FALSE
}

# Collapse only elbow stubs that take part in a crossing. This includes corner
# crossings between different cardinal rails; the corresponding leader becomes
# straight, while all conflict-free elbows retain their bend and stub lengths.
ggchord_collapse_crossed_elbows <- function(segments, lanes,
                                            max_passes = NULL) {
  if (nrow(segments) < 2 || length(lanes) == 0) return(segments)
  groups <- unique(segments$group)
  max_passes <- max_passes %||% length(groups)

  for (pass in seq_len(max_passes)) {
    bad <- integer(0)
    for (i in seq_len(nrow(segments) - 1L)) {
      gi <- segments$group[i]
      for (j in (i + 1L):nrow(segments)) {
        gj <- segments$group[j]
        if (gi == gj || is.na(lanes[gi]) || is.na(lanes[gj])) next
        if (ggchord_segments_cross(
          segments$x0[i], segments$y0[i], segments$x1[i], segments$y1[i],
          segments$x0[j], segments$y0[j], segments$x1[j], segments$y1[j]
        )) {
          bad <- c(bad, gi, gj)
        }
      }
    }
    bad <- unique(bad)
    if (length(bad) == 0) break

    changed <- FALSE
    for (g in bad) {
      rows <- which(segments$group == g)
      if (length(rows) < 2) next
      first <- rows[1]
      stub <- rows[length(rows)]
      if (segments$x0[stub] == segments$x1[stub] &&
          segments$y0[stub] == segments$y1[stub]) next
      # The final row ends at the text anchor. Move the preceding bend there
      # and collapse the horizontal stub to a zero-length segment.
      segments$x1[first] <- segments$x1[stub]
      segments$y1[first] <- segments$y1[stub]
      segments$x0[stub] <- segments$x1[stub]
      segments$y0[stub] <- segments$y1[stub]
      changed <- TRUE
    }
    if (!changed) break
  }

  segments
}

#' Rebuild straight leader-line segments after a final label de-overlap pass.
#' @noRd
ggchord_repel_segments <- function(gl, min_segment_length = 0.5) {
  n <- nrow(gl)
  empty <- data.frame(x0 = numeric(0), y0 = numeric(0),
                      x1 = numeric(0), y1 = numeric(0),
                      group = integer(0), stringsAsFactors = FALSE)
  if (n == 0) return(empty)

  if ("anchor_x" %in% names(gl)) {
    ax <- gl$anchor_x
    ay <- gl$anchor_y
  } else {
    ax <- gl$text_x
    ay <- gl$text_y
  }
  seg_dist <- sqrt((gl$text_x - ax)^2 + (gl$text_y - ay)^2)
  visible <- if ("text" %in% names(gl)) {
    !is.na(gl$text) & nzchar(gl$text)
  } else {
    rep(TRUE, n)
  }
  keep_seg <- seg_dist > min_segment_length & visible
  data.frame(
    x0 = ax[keep_seg], y0 = ay[keep_seg],
    x1 = gl$text_x[keep_seg], y1 = gl$text_y[keep_seg],
    group = which(keep_seg),
    stringsAsFactors = FALSE
  )
}

# Split leader lines at the real oriented rectangles of other labels. Covered
# pieces can be faded, clipped, or shown in full. The target label itself is a
# hard boundary when include_own is TRUE; it is never represented by a faded
# line running through its own text.
