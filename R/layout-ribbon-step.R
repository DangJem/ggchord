# Alignment ribbon geometry and mapped ribbon metadata.
ggchord_layout_ribbon_step <- function(
    debug, ends, lens, link_avoid, orientation, ribbon_alpha, ribbon_alpha_by, ribbon_alpha_range,
    ribbon_color_by, ribbon_color_scheme, ribbon_colors, ribbon_ctrl_point, ribbon_data,
    ribbon_direction, ribbon_direction_alpha, ribbon_direction_colors, ribbon_direction_linetypes,
    ribbon_gap_auto, ribbon_offset, ribbon_clearance, ribbon_normal_mm,
    ribbon_gap_mm, ribbon_avoid_strength,
    ribbon_linetype_by, ribbon_linetypes, ribbon_obstacles, ribbon_outline_by,
    ribbon_outline_colors, ribbonGap, seq_refs, seqRadius, seqs, starts, ring,
    domain_type = NULL) {
  # ====================================================================
  # Step 6: generate ribbon polygons
  # ====================================================================
  ribbon_polys <- NULL
  ribbon_color_info <- list(scheme = ribbon_color_scheme)
  ribbon_use_outline <- !is.null(ribbon_outline_by) || identical(ribbon_direction, "outline")
  ribbon_use_linetype <- !is.null(ribbon_linetype_by) || identical(ribbon_direction, "linetype")

  resolve_discrete_ribbon_values <- function(vals, supplied, default_fun, arg_name) {
    uniq <- unique(vals)
    if (is.null(supplied)) {
      return(setNames(default_fun(length(uniq)), uniq))
    }
    if (is.null(names(supplied))) {
      if (length(supplied) == 1) {
        return(setNames(rep(supplied, length(uniq)), uniq))
      }
      if (length(supplied) == length(uniq)) {
        return(setNames(as.character(supplied), uniq))
      }
      ggchord_stop(arg_name, " must be length 1 or match the number of unique values")
    }
    unknown <- setdiff(names(supplied), uniq)
    if (length(unknown) > 0) {
      ggchord_stop(arg_name, " contains unknown value(s): ", paste(unknown, collapse = ", "))
    }
    out <- setNames(default_fun(length(uniq)), uniq)
    out[names(supplied)] <- as.character(supplied)
    out
  }

  if (!is.null(ribbon_data) && nrow(ribbon_data) > 0) {
    ribbons <- list()
    cntValid <- 0
    cntInvalid <- 0

    # Pre-process ribbon colors
    singleCol <- NULL
    queryCols <- NULL

    if (ribbon_color_scheme == "single") {
      singleCol <- if (length(ribbon_colors) > 1) ribbon_colors[[1]] else ribbon_colors
    } else if (ribbon_color_scheme %in% c("query", "subject")) {
      queryCols <- ribbon_colors
    }

    # Pre-extract columns for faster iteration and validation.
    n_ribbons <- nrow(ribbon_data)
    rib_q <- ribbon_data$seq_id
    rib_s <- ribbon_data$seq_id2
    rib_qstart <- ribbon_data$start
    rib_qend <- ribbon_data$end
    rib_sstart <- ribbon_data$start2
    rib_send <- ribbon_data$end2
    rib_pident <- ribbon_data$identity_pct %||% rep(NA_real_, nrow(ribbon_data))

    valid <- rib_q %in% seqs & rib_s %in% seqs
    valid_idx <- which(valid)
    cntInvalid <- n_ribbons - length(valid_idx)

    ribbon_polys_list <- vector("list", length(valid_idx))
    ribbon_group <- integer(length(valid_idx))
    ribbon_fill <- character(length(valid_idx))
    ribbon_pident <- numeric(length(valid_idx))
    ribbon_value <- numeric(length(valid_idx))
    ribbon_alpha_vec <- numeric(length(valid_idx))
    ribbon_outline_vec <- character(length(valid_idx))
    ribbon_linetype_vec <- character(length(valid_idx))
    ribbon_dir_vec <- character(length(valid_idx))
    ribbon_q_gap <- numeric(length(valid_idx))
    ribbon_s_gap <- numeric(length(valid_idx))
    ribbon_q_n <- ribbon_s_n <- integer(length(valid_idx))
    ribbon_ring_cross_rows <- integer()
    ribbon_ring_cross_ids <- character()

    obstacle_index <- ggchord_obstacle_index(ribbon_obstacles, link_avoid)
    check_gap <- is.list(ribbon_ctrl_point) && isTRUE(ribbon_ctrl_point$check_corner_gap)
    along_units <- vapply(seq_refs, function(ref)
      sum(sqrt(diff(ref$path$x)^2 + diff(ref$path$y)^2)), numeric(1)) / lens
    horizontal_ref <- vapply(seq_refs, function(ref) diff(range(ref$path$y)) < 1e-12,
      logical(1))

    # Continuous / discrete value preparation on the valid rows only.
    alpha_norm <- rep(1, length(valid_idx))
    if (!is.null(ribbon_alpha_by)) {
      av <- as.numeric(ribbon_data[[ribbon_alpha_by]][valid_idx])
      if (length(av) > 1 && diff(range(av, na.rm = TRUE)) > 0) {
        rng <- range(av, na.rm = TRUE)
        alpha_norm <- (av - rng[1]) / (rng[2] - rng[1])
      } else {
        alpha_norm <- rep(0.5, length(av))
      }
      alpha_norm <- ribbon_alpha_range[1] +
        alpha_norm * (ribbon_alpha_range[2] - ribbon_alpha_range[1])
    }

    if (!is.null(ribbon_outline_by)) {
      ov <- as.character(ribbon_data[[ribbon_outline_by]][valid_idx])
      outline_map <- resolve_discrete_ribbon_values(
        ov, ribbon_outline_colors, chord_default_palette, "ribbon_outline_colors")
      ribbon_outline_vec <- unname(outline_map[ov])
    } else if (identical(ribbon_direction, "outline")) {
      ribbon_outline_vec <- rep("black", length(valid_idx))
    } else {
      ribbon_outline_vec <- rep("black", length(valid_idx))
    }

    if (!is.null(ribbon_linetype_by)) {
      lv <- as.character(ribbon_data[[ribbon_linetype_by]][valid_idx])
      linetype_map <- resolve_discrete_ribbon_values(
        lv, ribbon_linetypes,
        function(n) rep_len(c("solid", "dashed", "dotted", "dotdash",
                              "longdash", "twodash"), n),
        "ribbon_linetypes")
      ribbon_linetype_vec <- unname(linetype_map[lv])
    } else if (identical(ribbon_direction, "linetype")) {
      ribbon_linetype_vec <- rep("solid", length(valid_idx))
    } else {
      ribbon_linetype_vec <- rep("solid", length(valid_idx))
    }

    front_fallbacks <- 0L
    for (j in seq_along(valid_idx)) {
      i <- valid_idx[j]
      q <- rib_q[i]
      s <- rib_s[i]

      q_ref <- seq_refs[[q]]
      s_ref <- seq_refs[[s]]
      angles <- function(id, bounds) {
        fraction <- bounds / lens[id]
        if (orientation[id] != 1) fraction <- 1 - fraction
        starts[id] + fraction * (ends[id] - starts[id])
      }
      route <- if (inherits(ribbon_ctrl_point, "ggchord_link_route")) ribbon_ctrl_point else list()
      q_pt <- ggchord_cell_width(q, domain_type) == 0
      s_pt <- ggchord_cell_width(s, domain_type) == 0
      q_flip <- !is.null(ribbon_data$.ggchord_q_flip) && isTRUE(ribbon_data$.ggchord_q_flip[i])
      s_flip <- !is.null(ribbon_data$.ggchord_s_flip) && isTRUE(ribbon_data$.ggchord_s_flip[i])
      q_bounds <- ggchord_interval_front(rib_qstart[i], rib_qend[i], route$location_type %||% c("start", "end"), continuous = q_pt, flip = q_flip)
      s_bounds <- ggchord_interval_front(rib_sstart[i], rib_send[i], route$location_type2 %||% c("start", "end"), continuous = s_pt, flip = s_flip)
      if (identical(route$route, "radial") && is.null(ring))
        ggchord_stop("Radial ribbons require Circular rings")
      q_angles <- angles(q, q_bounds)
      s_angles <- angles(s, s_bounds)

      make_front <- function(id, bounds, other, other_angles, end_role) {
        ref <- seq_refs[[id]]
        radius <- seqRadius[[id]]
        offset <- (ribbon_offset[[end_role]][[id]] %||% 0) * ribbon_normal_mm
        # The curve mapper follows its left normal. Position uses the
        # outward normal, or the upward normal on a horizontal backbone.
        middle <- angles(id, mean(bounds))
        from <- map_to_curve(middle, radius, ref)
        normal <- map_to_curve(middle, radius + 1, ref) - from
        outward <- if (horizontal_ref[[id]]) normal[2L] else sum(normal * from)
        if (outward < 0) offset <- -offset
        n_front <- if (ggchord_opt("opt_adaptive_vertices", TRUE)) {
          span_rad <- abs(diff(angles(id, bounds)))
          max(4L, min(50L, as.integer(ceiling(span_rad / 0.04)) + 1L))
        } else 50L
        if (!ribbon_gap_auto) {
          displacement <- unname(ribbonGap[[id]]) + offset
          return(list(xy = map_to_curve_many(angles(id, seq(bounds[1L], bounds[2L],
            length.out = n_front)), radius + displacement, ref), gap = displacement))
        }
        to <- map_to_curve(mean(other_angles), seqRadius[[other]], seq_refs[[other]])
        direction <- if (sum(normal * (to - from)) >= 0) 1 else -1
        # Sequence drawing uses outward offsets (up for a horizontal path).
        # The curve mapper uses its left normal, which can point inward.
        side <- if (outward >= 0) direction else -direction
        gap_mm <- ggchord_endpoint_gap(ribbon_gap_mm, id,
          ribbon_data$.ggchord_source_row[i] %||% i) %||% .15
        baseline <- ggchord_ribbon_base_gap(ribbon_clearance, id, side,
          ribbon_normal_mm, gap_mm)
        obstacles <- obstacle_index[[id]]
        front <- ggchord_connection_front(bounds, obstacles, direction, link_avoid,
          baseline, ribbon_normal_mm, along_units[[id]], n = n_front,
          gap_mm = gap_mm, strength = ribbon_avoid_strength)
        a <- angles(id, front$position)
        gap <- direction * front$gap + offset
        xy <- map_to_curve_many(a, radius + gap, ref)
        raised <- any(front$gap > baseline)
        if (raised) base_xy <- map_to_curve_many(a, radius, ref)
        if (raised && ggchord_front_invalid(xy, base_xy)) {
          # A tightly curved path can fold back when the normal displacement
          # varies. Fall back to an enclosing front for this endpoint alone.
          gap <- rep(direction * max(front$gap) + offset, length(a))
          xy <- map_to_curve_many(a, radius + gap, ref)
          front_fallbacks <<- front_fallbacks + 1L
        } else if (raised && check_gap && direction > 0 && offset == 0 &&
                   gap_mm > 1e-8 && id != other) {
          xy <- ggchord_chord_front_clearance(xy, base_xy, id,
            ribbon_obstacles, gap_mm, ribbon_normal_mm)
        }
        list(xy = xy, gap = max(abs(gap)))
      }
      q_front <- make_front(q, q_bounds, s, s_angles, "query")
      s_front <- make_front(s, s_bounds, q, q_angles, "subject")
      q_coords <- q_front$xy
      s_coords <- s_front$xy
      q_gap <- ribbon_q_gap[j] <- q_front$gap
      s_gap <- ribbon_s_gap[j] <- s_front$gap

      ribbon_q_n[j] <- nrow(q_coords)
      ribbon_s_n[j] <- nrow(s_coords)
      # Bezier control points
      if (inherits(ribbon_ctrl_point, "ggchord_link_route")) {
        c1 <- (q_coords[1L, ] + s_coords[1L, ]) * (1 - ribbon_ctrl_point$curvature) / 2
        c2 <- (q_coords[nrow(q_coords), ] + s_coords[nrow(s_coords), ]) *
          (1 - ribbon_ctrl_point$curvature) / 2
      } else if (!is.null(ribbon_ctrl_point)) {
        if (is.list(ribbon_ctrl_point)) {
          cp <- ggchord_link_controls(ribbon_ctrl_point, i, c(0, 0))
          c1 <- cp[[1L]]
          c2 <- cp[[2L]]
        } else {
          if (length(ribbon_ctrl_point) == 2) {
            c1 <- c2 <- ribbon_ctrl_point
          } else if (length(ribbon_ctrl_point) == 4) {
            c1 <- ribbon_ctrl_point[1:2]
            c2 <- ribbon_ctrl_point[3:4]
          } else {
            warning("ribbon_ctrl_point vector must have length 2 or 4; using default values")
            c1 <- c2 <- c(0, 0)
          }
        }
      } else {
        mid_angle_q <- mean(q_angles)
        mid_angle_s <- mean(s_angles)
        mid_point_q <- map_to_curve(
          mid_angle_q, seqRadius[q] + q_gap * 0.5, q_ref
        )
        mid_point_s <- map_to_curve(
          mid_angle_s, seqRadius[s] + s_gap * 0.5, s_ref
        )
        c1 <- (mid_point_q + mid_point_s) / 2
        c2 <- c1
      }

      edge <- function(a, b, control, warn) {
        if (identical(route$route, "radial") && ring[[q]] != ring[[s]])
          return(ggchord_ring_connection(a, b, q, s, seqRadius, starts, ends,
            ring, route$crossing, i, warn = FALSE))
        if (inherits(ribbon_ctrl_point, "ggchord_link_route") && ribbon_ctrl_point$route == "straight")
          return(rbind(a, b))
        bezier_pts_fixed(a, b, control, control, n = n_edge)
      }
      n_edge <- if (inherits(ribbon_ctrl_point, "ggchord_link_route") && ribbon_ctrl_point$route == "straight") {
        2L
      } else {
        max(
          bezier_edge_n(q_coords[1, ], s_coords[1, ], c1, c1, 50L),
          bezier_edge_n(q_coords[nrow(q_coords), ], s_coords[nrow(s_coords), ], c2, c2, 50L)
        )
      }
      b1 <- edge(q_coords[1, ], s_coords[1, ], c1, FALSE)
      b2 <- edge(q_coords[nrow(q_coords), ], s_coords[nrow(s_coords), ], c2, FALSE)
      if (nrow(b1) != nrow(b2)) {
        n_sync <- max(nrow(b1), nrow(b2))
        if (nrow(b1) < n_sync) {
          t_src <- seq(0, 1, length.out = nrow(b1)); t_dst <- seq(0, 1, length.out = n_sync)
          b1 <- cbind(x = approx(t_src, b1[, 1L], t_dst)$y, y = approx(t_src, b1[, 2L], t_dst)$y)
        }
        if (nrow(b2) < n_sync) {
          t_src <- seq(0, 1, length.out = nrow(b2)); t_dst <- seq(0, 1, length.out = n_sync)
          b2 <- cbind(x = approx(t_src, b2[, 1L], t_dst)$y, y = approx(t_src, b2[, 2L], t_dst)$y)
        }
      }

      poly_xy <- cbind(
        x = c(q_coords[, 1], b2[, 1], rev(s_coords[, 1]), rev(b1[, 1])),
        y = c(q_coords[, 2], b2[, 2], rev(s_coords[, 2]), rev(b1[, 2]))
      )
      if (identical(route$route, "radial") && !is.null(ring) && ring[[q]] != ring[[s]]) {
        contour_hits <- union(
          union(attr(b1, "crossed_rings") %||% character(), attr(b2, "crossed_rings") %||% character()),
          ggchord_ribbon_ring_crossings(poly_xy, q, s, seqRadius, starts, ends, ring, 0)
        )
        if (length(contour_hits)) {
          if (identical(route$crossing, "error"))
            ggchord_stop("Connection row ", i, " crosses ring ", contour_hits[1L])
          if (identical(route$crossing, "avoid"))
            ggchord_stop("Connection row ", i, " has no available channel at ring ", contour_hits[1L])
          if (identical(route$crossing, "auto")) {
            ribbon_ring_cross_rows <- c(ribbon_ring_cross_rows, i)
            ribbon_ring_cross_ids <- union(ribbon_ring_cross_ids, contour_hits)
          }
        }
      }
      ribbon_polys_list[[j]] <- poly_xy
      ribbon_group[j] <- j

      dir_val <- ribbon_data$.ggchord_relative_direction[i]
      ribbon_dir_vec[j] <- dir_val

      if (ribbon_color_scheme == "identity_pct") {
        ribbon_pident[j] <- rib_pident[i]
      } else if (ribbon_color_scheme == "value") {
        ribbon_value[j] <- as.numeric(ribbon_data[[ribbon_color_by]][i])
      } else {
        ribbon_fill[j] <- switch(ribbon_color_scheme,
                                 single = singleCol,
                                 query = queryCols[q],
                                 subject = queryCols[s])
      }

      dir_alpha_factor <- if (identical(ribbon_direction, "alpha") && dir_val != "unknown") {
        as.numeric(ribbon_direction_alpha[dir_val])
      } else {
        1
      }
      ribbon_alpha_vec[j] <- ribbon_alpha * alpha_norm[j] * dir_alpha_factor

      if (!is.null(ribbon_outline_by)) {
        ribbon_outline_vec[j] <- unname(outline_map[as.character(ribbon_data[[ribbon_outline_by]][i])])
      } else if (identical(ribbon_direction, "outline")) {
        ribbon_outline_vec[j] <- as.character(ribbon_direction_colors[dir_val])
      }

      if (!is.null(ribbon_linetype_by)) {
        ribbon_linetype_vec[j] <- unname(linetype_map[as.character(ribbon_data[[ribbon_linetype_by]][i])])
      } else if (identical(ribbon_direction, "linetype")) {
        ribbon_linetype_vec[j] <- as.character(ribbon_direction_linetypes[dir_val])
      }
    }
    cntValid <- length(valid_idx)

    if (debug) {
      cat("Valid ribbons:", cntValid, "invalid ribbons:", cntInvalid, "
")
    }

    if (length(ribbon_ring_cross_rows)) {
      warning(sprintf(
        "geom_link_ribbon(): %d connection(s) cross intermediate ring(s): %s",
        length(ribbon_ring_cross_rows), paste(ribbon_ring_cross_ids, collapse = ", ")
      ), call. = FALSE)
    }
    if (cntValid > 0) {
      m <- do.call(rbind, ribbon_polys_list)
      polygon_sizes <- vapply(ribbon_polys_list, nrow, integer(1))
      group_vals <- rep(ribbon_group, times = polygon_sizes)
      source_row_vals <- rep(ribbon_data$.ggchord_source_row[valid_idx] %||% valid_idx,
        times = polygon_sizes)
      alpha_vals <- rep(ribbon_alpha_vec, times = polygon_sizes)
      outline_vals <- rep(ribbon_outline_vec, times = polygon_sizes)
      linetype_vals <- rep(ribbon_linetype_vec, times = polygon_sizes)
      dir_vals <- rep(ribbon_dir_vec, times = polygon_sizes)
      q_gap_vals <- rep(ribbon_q_gap, times = polygon_sizes)
      s_gap_vals <- rep(ribbon_s_gap, times = polygon_sizes)

      if (front_fallbacks > 0L) warning(sprintf(
        "Smooth avoidance used uniform fallback at %d endpoint(s) with reversed or crossing fronts",
        front_fallbacks), call. = FALSE)
      if (ribbon_color_scheme == "identity_pct") {
        ribbon_polys <- data.frame(
          x = m[, 1], y = m[, 2],
          identity_pct = rep(ribbon_pident, times = polygon_sizes),
          group = group_vals,
          source_row = source_row_vals,
          alpha = alpha_vals,
          outline_col = outline_vals,
          linetype_val = linetype_vals,
          direction = dir_vals,
          .q_n = rep(ribbon_q_n, polygon_sizes), .s_n = rep(ribbon_s_n, polygon_sizes),
          q_gap = q_gap_vals,
          s_gap = s_gap_vals,
          stringsAsFactors = FALSE
        )
      } else if (ribbon_color_scheme == "value") {
        ribbon_polys <- data.frame(
          x = m[, 1], y = m[, 2],
          value = rep(ribbon_value, times = polygon_sizes),
          group = group_vals,
          source_row = source_row_vals,
          alpha = alpha_vals,
          outline_col = outline_vals,
          linetype_val = linetype_vals,
          direction = dir_vals,
          .q_n = rep(ribbon_q_n, polygon_sizes), .s_n = rep(ribbon_s_n, polygon_sizes),
          q_gap = q_gap_vals,
          s_gap = s_gap_vals,
          stringsAsFactors = FALSE
        )
      } else {
        ribbon_polys <- data.frame(
          x = m[, 1], y = m[, 2],
          fill = rep(ribbon_fill, times = polygon_sizes),
          group = group_vals,
          source_row = source_row_vals,
          alpha = alpha_vals,
          outline_col = outline_vals,
          linetype_val = linetype_vals,
          direction = dir_vals,
          .q_n = rep(ribbon_q_n, polygon_sizes), .s_n = rep(ribbon_s_n, polygon_sizes),
          q_gap = q_gap_vals,
          s_gap = s_gap_vals,
          stringsAsFactors = FALSE
        )
      }
    } else {
      warning("No valid alignment data available for plotting")
    }
  }

  list(ribbon_polys = ribbon_polys, ribbon_use_outline = ribbon_use_outline,
    ribbon_use_linetype = ribbon_use_linetype)
}

# A disk in unrolled backbone coordinates is smaller at an inward shoulder.
# Correct only an actual shortfall, with an angular rotation of existing
# vertices. No endpoint, radius, ribbon control point or gap metadata moves.
ggchord_chord_front_clearance <- function(xy, base_xy, id, obstacles, gap, mm) {
  n <- nrow(xy)
  metric <- ggchord_render_context()$units_per_mm
  if (length(metric) != 2L || !isTRUE(abs(diff(metric)) < mm*1e-6)) return(xy)
  if (n < 4L || !NROW(obstacles) || length(obstacles$profile) != nrow(obstacles))
    return(xy)
  shapes <- lapply(obstacles$profile, attr, which = "arc_xy", exact = TRUE)
  if (!all(vapply(shapes, is.matrix, logical(1)))) return(xy)
  sizes <- vapply(shapes, nrow, integer(1))
  # Bound the pairwise scratch space; unsupported or ambiguous cases keep
  # the original front, including all other shoulders on that endpoint.
  if (any(sizes < 3L) || n * sum(as.double(sizes)) > 200000) return(xy)
  c0 <- do.call(rbind, shapes) / mm
  ends <- cumsum(sizes)
  next_vertex <- seq_len(nrow(c0)) + 1L
  next_vertex[ends] <- ends - sizes + 1L
  d0 <- c0[next_vertex, , drop = FALSE]
  own <- rep(as.character(obstacles$seq_id) == id, sizes)
  foot <- function(p, a, b) {
    u <- b - a
    t <- rowSums((p-a)*u) / pmax(rowSums(u*u), 1e-24)
    a + u * pmax(0, pmin(1, t))
  }
  pad <- min(.004, gap/100)
  violations <- function(z, repair = FALSE) {
    bound <- if (repair) gap + pad else gap
    a <- z[-n, , drop = FALSE]; b <- z[-1L, , drop = FALSE]
    near <- function(k) {
      outer(pmin(a[, k], b[, k]) - bound, pmax(c0[, k], d0[, k]), "<=") &
        outer(pmax(a[, k], b[, k]) + bound, pmin(c0[, k], d0[, k]), ">=")
    }
    pair <- which(near(1L) & near(2L), arr.ind = TRUE)
    if (!nrow(pair)) return(NULL)
    i <- pair[, 1L]; j <- pair[, 2L]
    a <- a[i, , drop = FALSE]; b <- b[i, , drop = FALSE]
    u <- c0[j, , drop = FALSE]; v <- d0[j, , drop = FALSE]
    if (any(ggchord_segments_cross(a[,1], a[,2], b[,1], b[,2],
        u[,1], u[,2], v[,1], v[,2], tol = 0))) return(FALSE)
    # On two disjoint segments a minimum involves at least one vertex.
    p <- rbind(foot(u, a, b), foot(v, a, b), a, b)
    q <- rbind(u, v, foot(a, u, v), foot(b, u, v))
    dist <- matrix(rowSums((p-q)^2), ncol = 4L)
    at <- seq_along(i) + length(i) * (max.col(-dist, ties.method = "first") - 1L)
    hit <- which(dist[at] < (gap - 1e-9)^2)
    if (!length(hit)) return(NULL)
    # Ignore deficits within the panel's 0.5% metric convergence tolerance.
    if (!repair || all(dist[at[hit]] >= (.995 * gap)^2) ||
        any(!own[j[hit]]) || any(dist[at[hit]] < (gap/2)^2)) return(FALSE)
    # Include both sides of a short corner, not an unrelated clear shoulder.
    h <- j[hit]
    local <- c(h, next_vertex[h], match(h, next_vertex))
    hit <- which(dist[at] < bound^2 & j %in% local)
    k <- at[hit]
    list(i = i[hit], edge = q[k, , drop = FALSE],
      normal = (p[k, , drop = FALSE] - q[k, , drop = FALSE]) / sqrt(dist[k]))
  }
  z <- xy / mm
  bad <- violations(z, TRUE)
  if (is.null(bad) || identical(bad, FALSE)) return(xy)
  # Support lines at the closest point constrain both ends of each short
  # segment. Bound the local nudge and retain angular order, including ties.
  step <- atan2(z[-n,1]*z[-1L,2] - z[-n,2]*z[-1L,1],
    rowSums(z[-n, , drop = FALSE] * z[-1L, , drop = FALSE]))
  t <- c(0, cumsum(abs(step))) * .3
  spread <- function(x) pmax(cummax(x+t)-t, rev(cummax(rev(x-t)))+t)
  plus <- minus <- numeric(n)
  for (i in list(bad$i, bad$i + 1L)) {
    p <- z[i, , drop = FALSE]
    distance <- rowSums((p-bad$edge)*bad$normal)
    speed <- p[,1]*bad$normal[,2] - p[,2]*bad$normal[,1]
    shift <- pmax(0, gap + pad - distance) / speed
    if (any(!is.finite(shift))) return(xy)
    for (k in seq_along(i)) {
      plus[i[k]] <- max(plus[i[k]], shift[k])
      minus[i[k]] <- max(minus[i[k]], -shift[k])
    }
  }
  plus <- spread(plus); minus <- spread(minus)
  if (any(plus > 1e-12 & minus > 1e-12)) return(xy)
  # Cap each rotation at .05 mm along the original backbone. Keep the
  # entire endpoint unchanged if a cap prevents complete clearance.
  radius <- sqrt(max(rowSums(base_xy^2))) / mm
  if (!is.finite(radius) || radius <= 0 || any(rowSums(z*z) > radius^2)) return(xy)
  limit <- min(.05, gap/8)/radius
  turn <- pmin(limit, pmax(-limit, plus - minus))
  turn[abs(turn) < 1e-12] <- 0
  if (any(turn[c(1L, n)] != 0)) return(xy)
  candidate <- xy*cos(turn) + cbind(-xy[,2], xy[,1])*sin(turn)
  if (!is.null(violations(candidate/mm)) || ggchord_front_invalid(candidate, base_xy))
    return(xy)
  candidate
}
