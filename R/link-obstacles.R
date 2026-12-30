# Internal provider protocol. Positive normal points toward increasing track
# radius in map_to_curve(), not necessarily away from the plot origin.
ggchord_empty_obstacles <- function() data.frame(seq_id = character(), start = numeric(),
  end = numeric(), side = character(), normal_min = numeric(), normal_max = numeric(),
  priority = numeric(), source_layer = character())

ggchord_outline_half_mm <- function(layer, mapping = NULL) {
  colour <- layer$aes_params$colour
  mapped <- layer$ggchord_input_mapping$colour %||% mapping$colour
  if (is.null(colour) && is.null(mapped)) colour <- layer$geom$default_aes$colour
  if (length(colour) && all(is.na(colour) | colour == "transparent")) return(0)
  width <- layer$aes_params$linewidth %||% layer$geom$default_aes$linewidth
  if (is.numeric(width)) max(0, width[is.finite(width)]) / 2 else 0
}

# Use trained, already-mapped channels, not the raw data or a second scale
# evaluation. The lookup is local to a render, panel, owner and source row.
ggchord_render_ink <- function(built) {
  panels <- vector("list", length(built$layout$panel_params))
  visible <- function(colour) {
    !is.na(colour) & colour != "transparent" & !grepl("^#[[:xdigit:]]{6}00$", colour)
  }
  for (i in seq_along(built$plot$layers)) {
    layer <- built$plot$layers[[i]]
    role <- layer$ggchord_type
    owner <- layer$ggchord_layer_id
    if (is.null(owner) || !isTRUE(role %in% c("seq", "gene_poly", "ribbon"))) next
    data <- built$data[[i]]
    aliases <- layer$ggchord_key_aliases
    if (length(aliases)) data <- ggchord_alias_aes(data, setNames(names(aliases), aliases))
    raw <- layer$data
    if (!is.data.frame(raw) || !NROW(data) || nrow(raw) != nrow(data) ||
        is.null(data$linewidth) || is.null(data$colour)) next
    # These layers are rendered by identity Stats on one expanded row per
    # vertex. Use a group representative, not the grouper's integer as an ID.
    key <- if (role == "seq") raw$display_instance_id %||% raw$seq_id else raw$source_row
    if (is.null(key)) next
    # Path vertices are consecutive. Avoid hashing a data frame of every
    # vertex for dense ribbons; repeated parts are combined by owner below.
    n <- nrow(data)
    group <- data$group
    panel <- as.integer(data$PANEL)
    at <- which(!is.na(key) & c(TRUE, group[-1L] != group[-n] | panel[-1L] != panel[-n]))
    if (role == "seq") at <- at[raw$.component[at] %in% c("band", "path")]
    if (role == "gene_poly") at <- at[raw$.component[at] %in% c("polygon", "path")]
    if (!length(at)) next
    key <- as.character(key[at])
    d <- data[at, , drop = FALSE]
    if (role == "gene_poly") {
      if (!identical(layer$geom_params$adaptive_outline, FALSE)) {
        small <- d$.panel_shape %in% c("diamond", "chevron", "lollipop")
        d$linewidth[small] <- pmin(d$linewidth[small], .18)
      }
      parts <- d$.shape_part
      parts[is.na(parts)] <- "body"
      d <- ggchord_shape_part_styles(d, d$.shape_spec, parts,
        layer$geom_params$body_style_explicit)
    }
    # GeomPolygon applies alpha to fill only; GeomPath applies it to colour.
    path <- rep(FALSE, nrow(d))
    if (!is.null(raw$.component)) path <- raw$.component[at] %in% "path"
    if (!is.null(d$.shape_paint)) path <- path | d$.shape_paint %in% "path"
    outline <- d$colour
    if (any(path)) outline[path] <- alpha(outline[path], d$alpha[path])
    pen <- visible(outline) & is.finite(d$linewidth) & d$linewidth > 0 &
      !is.na(d$linetype) & !d$linetype %in% c("blank", "0")
    if (role == "gene_poly" && !is.null(d$.shape_paint))
      pen <- pen & !d$.shape_paint %in% "fill"
    half <- ifelse(pen, d$linewidth / 2, 0)
    mark <- pen
    if (role == "seq" && !is.null(d$fill)) {
      if (is.list(d$fill)) mark[!path & !pen] <- NA else
        mark <- mark | (!path & visible(alpha(d$fill, d$alpha)))
    }
    for (k in unique(panel[at])) {
      rows <- which(panel[at] == k)
      if (anyDuplicated(key[rows])) {
        parts <- split(rows, key[rows])
        widths <- vapply(parts, function(j) max(half[j]), numeric(1))
        presence <- if (role == "seq") vapply(parts, function(j) any(mark[j]), logical(1))
      } else {
        widths <- setNames(half[rows], key[rows])
        presence <- if (role == "seq") setNames(mark[rows], key[rows])
      }
      panels[[k]][[owner]] <- list(half = widths, visible = presence)
    }
  }
  panels
}

ggchord_ink_context <- function(context, ink) {
  if (!length(ink)) return(context)
  if (!length(context$facet_contexts)) context$layer_ink <- ink[[1L]] else
    for (i in seq_along(context$facet_contexts))
      context$facet_contexts[[i]]$layer_ink <- ink[[i]]
  context
}

ggchord_ink_lookup <- function(layer, keys, field) {
  owner <- layer$ggchord_layer_id
  if (is.null(owner)) return(rep(NA, length(keys)))
  values <- ggchord_render_context()$layer_ink[[owner]][[field]]
  rows <- layer$ggchord_params$ink_source_rows
  if (length(rows) && !identical(layer$ggchord_type, "seq")) keys <- rows[keys]
  if (is.null(values)) return(rep(NA, length(keys)))
  unname(values[as.character(keys)])
}

ggchord_ink_visible <- function(layer, keys) ggchord_ink_lookup(layer, keys, "visible")

ggchord_ink_half_mm <- function(layer, keys, mapping = NULL) {
  width <- ggchord_ink_lookup(layer, keys, "half")
  if (anyNA(width)) width[is.na(width)] <- ggchord_outline_half_mm(layer, mapping)
  width
}

# The gap vector is per sequence. The extra pen is per ribbon, and the
# radial layout may still need its upper bound when sizing the central hole.
ggchord_endpoint_gap <- function(gaps, id, row) {
  corrections <- attr(gaps, "pen_correction")
  if (is.null(corrections)) return(gaps[[id]])
  delta <- corrections[as.character(row)]
  gaps[[id]] + if (is.na(delta)) 0 else unname(delta)
}

ggchord_ribbon_gap_mm <- function(params, ids, layer = NULL, mapping = NULL) {
  default <- if (is.null(params$front_gap_mm)) .15 else .4
  gap <- process_sequence_param(params$front_gap_mm, ids, "gap", default)
  if (!is.null(layer) && !is.null(params$front_gap_mm)) {
    half <- ggchord_render_context()$layer_ink[[layer$ggchord_layer_id]]$half
    rows <- layer$ggchord_params$ink_source_rows
    if (length(half) && length(rows)) half <- setNames(half[as.character(rows)], seq_along(rows))
    half <- half[is.finite(half)]
    if (length(half)) {
      gap <- gap + max(half)
      if (min(half) != max(half)) attr(gap, "pen_correction") <- half - max(half)
    } else gap <- gap + ggchord_outline_half_mm(layer, mapping)
  }
  gap
}

ggchord_backbone_clearance <- function(plot, ids) {
  positive <- negative <- setNames(numeric(length(ids)), ids)
  instances <- plot$ggchord$display_instances
  for (layer in plot$layers) {
    if (!identical(layer$ggchord_type, "seq")) next
    params <- layer$ggchord_params
    if (identical(params$seq_style, "none")) next
    # Match the rendered layer's resolved rows, including display instances.
    source <- ggchord_resolve_layer_input(layer, plot$ggchord$data$seq_data)
    visible <- ids %in% as.character(source$seq_id)
    if (!any(visible)) next
    thickness <- params$seq_thickness_mm
    if (!is.null(instances)) {
      thickness <- ggchord_instance_param(thickness, instances)
    }
    half <- if (identical(params$seq_style, "single")) 0 else
      process_sequence_param(thickness, ids, "thickness", 1) / 2
    shift <- ggchord_position_values(params$feature_position, "offset",
      data.frame(seq_id = ids), plot$ggchord)
    mapping <- if (isTRUE(layer$inherit.aes)) plot$mapping else NULL
    edge <- half + ggchord_ink_half_mm(layer, ids, mapping)
    positive[visible] <- pmax(positive[visible], (shift + edge)[visible])
    negative[visible] <- pmax(negative[visible], (edge - shift)[visible])
  }
  list(positive = positive, negative = negative)
}

# Keep only changes of slope in each outline. Duplicate along-axis positions
# represent the vertical edges of a glyph and retain both extremes.
ggchord_obstacle_profile <- function(pos, offset) {
  tolerance <- max(1, abs(pos)) * 1e-12
  at <- order(pos)
  groups <- cumsum(c(TRUE, diff(pos[at]) > tolerance))
  stations <- pos[at][!duplicated(groups)]
  pos[at] <- stations[groups]
  if (length(stations) < 2L) return(NULL)
  edges <- c(seq_along(pos)[-1L], 1L)
  envelope <- vapply(stations, function(x) {
    hits <- x >= pmin(pos, pos[edges]) & x <= pmax(pos, pos[edges])
    t <- (x - pos[hits]) / (pos[edges[hits]] - pos[hits])
    values <- offset[hits] + t * (offset[edges[hits]] - offset[hits])
    range(values[is.finite(values)], offset[pos == x])
  }, numeric(2))
  turns <- function(y) which(abs(diff(diff(y) / diff(stations))) > 1e-7) + 1L
  keep <- sort(unique(c(1L, turns(envelope[1L, ]), turns(envelope[2L, ]), length(stations))))
  cbind(pos = stations[keep], low = envelope[1L, keep], high = envelope[2L, keep])
}

# Recover a continuous station along the rendered backbone. Projecting only
# onto the sample vertices can merge distinct shoulders of a short arrow.
ggchord_obstacle_station <- function(xy, ref, radius, path) {
  if (isTRUE(ref$circle)) {
    angles <- atan2(xy[, 2L], xy[, 1L])
    middle <- mean(range(ref$angles))
    angles <- angles + 2 * pi * round((middle - angles) / (2 * pi))
    return(cbind(angle = angles,
      offset = 2 * ref$r0 - radius - sqrt(rowSums(xy^2))))
  }
  base <- path$base
  base_x <- base[, 1L]; base_y <- base[, 2L]
  delta_x <- path$delta[, 1L]; delta_y <- path$delta[, 2L]
  nearby_x <- base_x[path$coarse]; nearby_y <- base_y[path$coarse]
  t(vapply(seq_len(nrow(xy)), function(i) {
    point_x <- xy[i, 1L]; point_y <- xy[i, 2L]
    distance <- (nearby_x - point_x)^2 + (nearby_y - point_y)^2
    reach <- (sqrt(min(distance)) + 10 * path$step)^2
    local <- path$coarse[distance <= reach]
    at <- seq.int(max(1L, min(local) - 10L), min(nrow(base) - 1L, max(local) + 10L))
    dx <- delta_x[at]; dy <- delta_y[at]
    rx <- point_x - base_x[at]; ry <- point_y - base_y[at]
    fraction <- pmin(1, pmax(0, (rx * dx + ry * dy) / path$length2[at]))
    rest_x <- rx - fraction * dx
    rest_y <- ry - fraction * dy
    best <- which.min(rest_x^2 + rest_y^2)
    j <- at[best]
    f <- fraction[best]
    normal <- (1 - f) * path$normal[j, ] + f * path$normal[j + 1L, ]
    c(angle = (1 - f) * ref$angles[j] + f * ref$angles[j + 1L],
      offset = sum(c(rest_x[best], rest_y[best]) * normal))
  }, numeric(2)))
}

ggchord_entity_obstacles <- function(layer, layout, input) {
  if (isTRUE(layout$collinear)) {
    return(ggchord_collinear_entity_obstacles(layer, layout, input))
  }
  polys <- layout$gene_polys
  if (is.null(input) || !nrow(input) || !nrow(polys)) return(ggchord_empty_obstacles())
  refs <- layout$sequence_reference
  paths <- lapply(names(refs$refs), function(id) {
    ref <- refs$refs[[id]]
    if (isTRUE(ref$circle)) return(NULL)
    base <- map_to_curve_many(ref$angles, refs$radius[id], ref)
    outward <- map_to_curve_many(ref$angles, refs$radius[id] + 1, ref) - base
    coarse <- unique(c(seq.int(1L, nrow(base), by = 20L), nrow(base)))
    delta <- diff(base)
    length2 <- rowSums(delta^2)
    list(base = base, normal = outward, coarse = coarse, delta = delta,
      length2 = pmax(length2, .Machine$double.eps), step = sqrt(max(length2)))
  })
  names(paths) <- names(refs$refs)
  grp_idx <- split(seq_len(nrow(polys)), polys$group)
  px_all <- polys$x; py_all <- polys$y
  psrc_all <- polys$source_row
  pshape_all <- polys$feature_shape
  in_seq_ids <- as.character(input$seq_id)
  layer_id <- layer$ggchord_layer_id
  rot_neg <- -layout$rotation
  cap <- length(grp_idx) + 16L
  o_seq <- character(cap); o_start <- numeric(cap); o_end <- numeric(cap)
  o_side <- character(cap); o_nmin <- numeric(cap); o_nmax <- numeric(cap)
  o_stroke <- numeric(cap); o_prof <- vector("list", cap)
  k_out <- 0L
  for (rows in grp_idx) {
    r1 <- rows[1L]
    srow <- psrc_all[r1]
    stroke_mm <- ggchord_ink_half_mm(layer, srow)
    id <- in_seq_ids[srow]
    ref <- refs$refs[[id]]
    # Project the actual rendered polygon, including lollipop heads and stems.
    xy <- ggchord_rotate_points(cbind(px_all[rows], py_all[rows]), rot_neg)
    station <- ggchord_obstacle_station(xy, ref, refs$radius[id], paths[[id]])
    offset <- station[, "offset"]
    f <- (station[, "angle"] - refs$starts[id]) / (refs$ends[id] - refs$starts[id])
    if (refs$orientation[id] != 1) f <- 1 - f
    size <- unname(refs$lens[id])
    pos <- unname(f * size)
    if (isTRUE(ref$periodic)) {
      pos <- pos - size * c(0, cumsum(round(diff(pos) / size)))
      pos <- pos - floor(min(pos) / size) * size
    }
    lo <- min(offset); hi <- max(offset)
    profile <- ggchord_obstacle_profile(pos, offset)
    # Keep the true contour for the final curved-front clearance check.
    if (is.matrix(profile) && !is.null(pshape_all) && identical(pshape_all[r1], "block") &&
        isTRUE(stroke_mm == 0) && !isTRUE(ref$circle) && !isTRUE(ref$periodic))
      attr(profile, "arc_xy") <- xy
    extent <- range(pos)
    shifts <- 0
    # Keep a seam-crossing contour local to the two ends of a full circle.
    if (isTRUE(ref$periodic)) {
      if (extent[1L] < 0) shifts <- c(shifts, size)
      if (extent[2L] > size) shifts <- c(shifts, -size)
    }
    side_str <- if (lo >= 0) "positive" else if (hi <= 0) "negative" else "both"
    for (shift in shifts) {
      k_out <- k_out + 1L
      if (k_out > cap) {
        new_cap <- cap * 2L
        length(o_seq) <- new_cap; length(o_start) <- new_cap; length(o_end) <- new_cap
        length(o_side) <- new_cap; length(o_nmin) <- new_cap; length(o_nmax) <- new_cap
        length(o_stroke) <- new_cap; length(o_prof) <- new_cap
        cap <- new_cap
      }
      local <- profile
      if (!is.null(local)) local[, "pos"] <- local[, "pos"] + shift
      ends <- pmin(size, pmax(0, extent + shift))
      o_seq[k_out] <- id
      o_start[k_out] <- ends[1L]
      o_end[k_out] <- ends[2L]
      o_side[k_out] <- side_str
      o_nmin[k_out] <- lo
      o_nmax[k_out] <- hi
      o_stroke[k_out] <- stroke_mm
      o_prof[[k_out]] <- local
    }
  }
  if (!k_out) return(ggchord_empty_obstacles())
  idx <- seq_len(k_out)
  list2DF(list(
    seq_id = o_seq[idx], start = o_start[idx], end = o_end[idx],
    side = o_side[idx], normal_min = o_nmin[idx], normal_max = o_nmax[idx],
    priority = rep(1, k_out), source_layer = rep(layer_id, k_out),
    stroke_mm = o_stroke[idx], profile = I(o_prof[idx])
  ))
}

ggchord_obstacle_index <- function(obstacles, avoid) {
  if (identical(avoid, "none") || !NROW(obstacles)) return(list())
  split(obstacles, obstacles$seq_id)
}

ggchord_ribbon_base_gap <- function(clearance, id, direction, normal_mm, gap_mm = .15) {
  side <- if (direction >= 0) "positive" else "negative"
  ((clearance[[side]][[id]] %||% .45) + gap_mm) * normal_mm
}

# The outside of a disk swept along each outline segment. In the local
# (distance, normal) frame, a segment of slope m reaches its highest offset
# at the source station shifted by padding * m / sqrt(1 + m^2).
ggchord_front_outline <- function(profile, direction, along, padding, normal_mm) {
  stations <- profile[, "pos"]
  x <- (stations - stations[1L]) * along
  y <- if (direction > 0) profile[, "high"] else -profile[, "low"]
  slope <- diff(y) / diff(x)
  turn <- c(pi / 2, atan(slope), -pi / 2)
  # Per-corner adaptive chord spacing instead of subdividing every vertex by the single sharpest turn.
  step <- 4 * asin(sqrt(.009 * normal_mm / (2 * padding)))
  t0 <- turn[-length(turn)]; t1 <- turn[-1L]
  counts <- pmax(1L, pmin(256L, ceiling(abs(t1 - t0) / step)))
  knots <- unlist(lapply(seq_along(counts), function(k) {
    frac <- seq(0, 1, length.out = counts[k] + 1L)
    ang <- t0[k] * (1 - frac) + t1[k] * frac
    (x[k] - padding * sin(ang)) / along + stations[1L]
  }), use.names = FALSE)
  list(stations = stations, x = x, y = y, slope = slope,
    shift = padding * sin(turn[-c(1L, length(turn))]), knots = knots)
}

ggchord_front_outline_at <- function(outline, positions, along, padding) {
  x <- outline$x
  y <- outline$y
  u <- (positions - outline$stations[1L]) * along
  peak <- rep(-Inf, length(u))
  # The front may be traversed in either direction. Index the stations once
  # so each swept outline segment visits only positions in its support.
  ordered <- order(u)
  sorted <- u[ordered]
  first <- findInterval(head(x, -1L) - padding, sorted, left.open = TRUE) + 1L
  last <- findInterval(tail(x, -1L) + padding, sorted)
  for (i in which(first <= last)) {
    at <- ordered[seq.int(first[i], last[i])]
    source <- pmax(x[i], pmin(u[at] + outline$shift[i], x[i + 1L]))
    height <- y[i] + (source - x[i]) * outline$slope[i] +
      sqrt(pmax(0, padding^2 - (source - u[at])^2))
    peak[at] <- pmax(peak[at], height)
  }
  peak
}

# The front is sampled at the backbone's usual cadence plus the knots of
# nearby obstacles. Ramps are defined in physical length, independently
# of the alignment span, and only touch the side facing the destination.
ggchord_connection_front <- function(bounds, obstacles, direction, avoid,
    base, normal_mm, along_per_position, n = 2L, gap_mm = .30, strength = .5) {
  positions <- seq(bounds[1L], bounds[2L], length.out = n)
  gap <- rep(base, n)
  if (!NROW(obstacles) || identical(avoid, "none") || direction == 0)
    return(list(position = positions, gap = gap))
  clearance <- if (direction > 0) obstacles$normal_max else -obstacles$normal_min
  stroke <- obstacles$stroke_mm %||% rep(0, NROW(obstacles))
  stroke[!is.finite(stroke)] <- 0
  # Small extra margin bounds the error from connecting samples of a corner arc.
  # Bound subdivision even for very large gaps: if 256 chords per half
  # turn would exceed the tolerance, circumscribe rather than cut the disk.
  requested <- (gap_mm + stroke) * normal_mm
  padding <- pmax(requested + .01 * normal_mm, requested / cos(pi / 512))
  height <- pmax(0, clearance + padding - base)
  along <- max(along_per_position, .Machine$double.eps)
  # Bound the search by the tallest point. The actual tails below use
  # each terminal height independently, not the height of the whole glyph.
  reach <- .15 + 1.35 * strength
  transition <- (padding + pmin(2.4 * normal_mm, height) * reach) / along
  ends <- range(bounds)
  keep <- which(clearance > 0 & height > 0 &
    obstacles$start - transition < ends[2L] & obstacles$end + transition > ends[1L])
  if (!length(keep)) return(list(position = positions, gap = gap))
  if (identical(avoid, "uniform")) {
    active <- keep[obstacles$start[keep] <= ends[2L] & obstacles$end[keep] >= ends[1L]]
    return(list(position = positions,
      gap = rep(max(base, clearance[active] + padding[active]), n)))
  }
  outlines <- lapply(keep, function(i) {
    profile <- obstacles$profile[[i]]
    pad <- padding[i]
    if (is.matrix(profile)) {
      outline <- ggchord_front_outline(profile, direction, along, pad, normal_mm)
      edges <- outline$stations[c(1L, length(outline$stations))]
      top <- outline$y[c(1L, length(outline$y))]
    } else {
      # A point or a provider without a polygon has a flat cap.
      edges <- c(obstacles$start[i], obstacles$end[i])
      top <- rep(clearance[i], 2L)
      step <- 4 * asin(sqrt(.009 * normal_mm / (2 * pad)))
      count <- max(6L, min(128L, ceiling(pi / (2 * step))))
      arc <- seq(0, pi / 2, length.out = count + 1L)
      outline <- list(knots = as.vector(edges + outer(c(-1, 1), pad * sin(arc) / along)))
    }
    # Leave the swept disk tangentially at slope -m, then round the last
    # third of the descent with a quadratic tangent to the baseline.
    # This convex continuation never cuts the concave corner arc.
    m <- (4 / 3) / reach * pmax(1, (top + pad - base) / (2.4 * normal_mm))
    start <- pad * m / sqrt(1 + m^2)
    h <- pmax(0, top - base + pad / sqrt(1 + m^2))
    span <- (4 / 3) * h / m
    ramps <- start + outer(span, c(0, seq(.5, 1, length.out = 7L)))
    outline$knots <- c(outline$knots, edges, edges + c(-1, 1) * ramps / along)
    outline$edges <- edges
    outline$start <- start
    outline$height <- h
    outline$span <- span
    outline
  })
  points <- unlist(lapply(outlines, `[[`, "knots"), use.names = FALSE)
  if (n > 1L) positions <- sort(unique(c(positions,
    points[points > ends[1L] & points < ends[2L]])), decreasing = diff(bounds) < 0)
  bump <- numeric(length(positions))
  for (j in seq_along(keep)) {
    i <- keep[j]
    outline <- outlines[[j]]
    left <- outline$edges[1L] - positions
    right <- positions - outline$edges[2L]
    distance <- pmax(left, right, 0)
    at <- which(distance <= transition[i])
    if (!length(at)) next
    d <- distance[at] * along
    if (is.null(outline$slope)) {
      peak <- ifelse(d <= padding[i],
        clearance[i] + sqrt(pmax(0, padding[i]^2 - d^2)), -Inf)
    } else {
      peak <- ggchord_front_outline_at(outline, positions[at], along, padding[i])
    }
    side <- ifelse(left[at] > 0, 1L, 2L)
    u <- (d - outline$start[side]) / pmax(outline$span[side], .Machine$double.eps)
    tail_height <- outline$height[side] * ifelse(u < 0, 0,
      ifelse(u < .5, 1 - (4 / 3) * u, (4 / 3) * pmax(0, 1 - u)^2))
    # Union, not incremental soft maxima: duplicates and row order cannot
    # inflate the clearance. Interpolation across a valley rounds it locally.
    bump[at] <- pmax(bump[at], peak - base, tail_height)
  }
  list(position = positions, gap = base + bump)
}

ggchord_collect_obstacles <- function(plot, cache) {
  providers <- which(vapply(plot$layers, function(l) is.function(l$ggchord_obstacle_provider), logical(1)))
  if (!length(providers)) return(ggchord_empty_obstacles())
  seq_layers <- which(vapply(plot$layers, function(l) identical(l$ggchord_type, "seq"), logical(1)))
  parts <- lapply(providers, function(i) {
    layer <- plot$layers[[i]]
    body <- cache$bodies[[layer$ggchord_layer_id]]
    if (!is.null(body)) {
      layout <- ggchord_body_layout(cache$reference, body)
      input <- body$input
    } else {
      layout <- cache$reference
      input <- ggchord_resolve_layer_input(layer, ggchord_annotation_fallback(plot$ggchord$data))
    }
    out <- layer$ggchord_obstacle_provider(layer, layout, input)
    ggchord_require_columns(out, names(ggchord_empty_obstacles()), "obstacle provider")
    numeric <- c("start", "end", "normal_min", "normal_max", "priority")
    if (any(!vapply(out[numeric], is.numeric, logical(1))) || any(!is.finite(as.matrix(out[numeric]))) ||
        any(out$start > out$end | out$normal_min > out$normal_max) ||
        any(!out$side %in% c("positive", "negative", "both"))) ggchord_stop("Invalid obstacle provider ranges")
    out
  })
  ggchord_rbind_fill(parts)
}

ggchord_gap_profile <- function(pos, id, obstacles, avoid = "smooth", close_gap = .035) {
  out <- rep(close_gap, length(pos))
  if (avoid == "none" || is.null(obstacles) || !nrow(obstacles) || !length(pos)) return(out)
  obs <- obstacles[obstacles$seq_id == id & obstacles$normal_max > 0 & obstacles$side != "negative",,drop=FALSE]
  if (!nrow(obs)) return(out)
  if (avoid == "uniform") {
    hit <- obs$start <= max(pos) & obs$end >= min(pos)
    if (any(hit)) out[] <- max(close_gap, obs$normal_max[hit] + .025)
    return(out)
  }
  transition <- max(diff(range(pos)) * .08, 1)
  for (i in seq_len(nrow(obs))) {
    distance <- pmax(obs$start[i] - pos, pos - obs$end[i], 0)
    weight <- ifelse(distance < transition, (1 + cos(pi * pmin(distance / transition, 1))) / 2, 0)
    out <- pmax(out, close_gap + pmax(0, obs$normal_max[i] + .025 - close_gap) * weight)
  }
  out
}

# Detect only new local front failures, not legitimate crossed alignments.
ggchord_front_invalid <- function(xy, baseline) {
  a <- diff(xy); b <- diff(baseline)
  if (any(rowSums(a * b) < -1e-10)) return(TRUE)
  n <- nrow(xy)
  if (n < 4) return(FALSE)
  start <- xy[-n, , drop = FALSE]
  tip <- xy[-1L, , drop = FALSE]
  low <- pmin(start, tip)
  high <- pmax(start, tip)
  for (i in seq_len(n - 3L)) {
    j <- which(seq_len(n - 1L) > i + 1L &
      high[, 1L] >= low[i, 1L] & low[, 1L] <= high[i, 1L] &
      high[, 2L] >= low[i, 2L] & low[, 2L] <= high[i, 2L])
    if (!length(j)) next
    u <- a[i, ]; v <- a[j, , drop = FALSE]
    den <- u[1L] * v[, 2L] - u[2L] * v[, 1L]
    keep <- abs(den) >= 1e-12
    if (!any(keep)) next
    w <- sweep(start[j[keep], , drop = FALSE], 2L, start[i, ], "-")
    v <- v[keep, , drop = FALSE]; den <- den[keep]
    t <- (w[, 1L] * v[, 2L] - w[, 2L] * v[, 1L]) / den
    s <- (w[, 1L] * u[2L] - w[, 2L] * u[1L]) / den
    if (any(t > 1e-8 & t < 1 - 1e-8 & s > 1e-8 & s < 1 - 1e-8)) return(TRUE)
  }
  FALSE
}
