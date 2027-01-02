# Sequence-local geometry. The layout keeps along-axis positions and normal
# offsets separate, including when a backbone is subsequently bent.

ggchord_collinear_x <- function(pos, id, ref) {
  pw <- ref$piecewise
  if (!is.null(pw)) {
    mapped <- ggchord_piecewise_map(pos, id, pw)
    sequence_length <- unname(ref$display_lens[id])
  } else {
    mapped <- pos
    sequence_length <- unname(ref$lens[id])
  }
  orientation <- unname(ref$orientation[id])
  ifelse(rep_len(orientation, length(pos)) == 1,
    mapped, rep_len(sequence_length, length(pos)) - mapped) * ggchord_collinear_scale(id, ref) +
    rep_len(unname(ref$x_offset[id] %||% 0), length(pos))
}

ggchord_collinear_scale <- function(id, ref) {
  if (length(ref$x_scale) == 1L) unname(ref$x_scale) else unname(ref$x_scale[id])
}

# Obstacles record signed distances from a horizontal backbone. Only entities
# on the side facing the destination can move a connection endpoint.
ggchord_collinear_gap_profile <- function(
    pos, id, direction, obstacles, avoid = "none", close_gap = .035) {
  out <- rep(close_gap, length(pos))
  if (identical(avoid, "none") || is.null(obstacles) || !nrow(obstacles) ||
      !length(pos)) return(out)
  obs <- obstacles[obstacles$seq_id == id, , drop = FALSE]
  if (!nrow(obs)) return(out)
  clearance <- if (direction > 0) obs$normal_max else -obs$normal_min
  keep <- is.finite(clearance) & clearance > 0
  obs <- obs[keep, , drop = FALSE]
  clearance <- clearance[keep]
  if (!nrow(obs)) return(out)
  if (identical(avoid, "uniform")) {
    hit <- obs$start <= max(pos) & obs$end >= min(pos)
    if (any(hit)) out[] <- max(close_gap, clearance[hit] + .025)
    return(out)
  }
  transition <- max(diff(range(pos)) * .08, 1)
  for (i in seq_len(nrow(obs))) {
    distance <- pmax(obs$start[i] - pos, pos - obs$end[i], 0)
    weight <- ifelse(distance < transition,
      (1 + cos(pi * pmin(distance / transition, 1))) / 2, 0)
    out <- pmax(out,
      close_gap + pmax(0, clearance[i] + .025 - close_gap) * weight)
  }
  out
}

ggchord_collinear_controls <- function(from, to, control = NULL,
                                       row = 1L, edge = NULL) {
  if (!is.null(control)) {
    controls <- ggchord_link_controls(control, row, (from + to) / 2)
    if (!is.null(edge)) controls <- rep(controls[edge], 2L)
    return(controls)
  }
  middle_y <- (from[2L] + to[2L]) / 2
  list(c(from[1L], middle_y), c(to[1L], middle_y))
}

# The normal derivative of a cubic whose controls swap the two endpoints
# vanishes at the midpoint. Keep enough separation there to preserve the
# apparent width of a ribbon, even at maximum requested curvature.
ggchord_connection_bend <- function(route) {
  strength <- route$curvature %||% .5
  strength - max(0, strength - .5) / 2
}

# A positive bulge requests an outside route for non-neighbouring rows.
# Solve the cubic at each intervening backbone, using the inside ribbon edge.
# This also works for flipped references and separately aligned display windows.
ggchord_outside_controls <- function(route, frames, endpoints, from, to) {
  if (!inherits(route, "ggchord_link_route") || !isTRUE(route$explicit_bulge) || route$bulge <= 0 ||
      !identical(route$route, "curve") || from[2L] == to[2L]) return(NULL)
  fraction <- (frames$y - from[2L]) / (to[2L] - from[2L])
  between <- which(fraction > 0 & fraction < 1 & !frames$seq_id %in% endpoints)
  if (!length(between)) return(NULL)
  bend <- ggchord_connection_bend(route)
  y_curve <- function(t) 3 * (1 - t)^2 * t * bend +
    3 * (1 - t) * t^2 * (1 - bend) + t^3
  t <- vapply(fraction[between], function(f)
    stats::uniroot(function(t) y_curve(t) - f, c(0, 1), tol = 1e-8)$root, numeric(1))
  clearance <- route$bulge * max(frames$xmax - frames$xmin)
  control_x <- max((frames$xmax[between] + clearance -
    (1 - t)^3 * from[1L] - t^3 * to[1L]) / (3 * t * (1 - t)))
  dy <- to[2L] - from[2L]
  list(c(control_x, from[2L] + bend * dy), c(control_x, to[2L] - bend * dy))
}

ggchord_collinear_ribbons <- function(p, layout) {
  input <- p$ribbon_data
  if (is.null(input) || !nrow(input)) return(NULL)
  ref <- layout$sequence_reference
  valid <- which(input$seq_id %in% layout$seqs & input$seq_id2 %in% layout$seqs)
  if (!length(valid)) {
    warning("No valid alignment data available for plotting", call. = FALSE)
    return(NULL)
  }
  scheme <- p$ribbon_color_scheme %||% "identity_pct"
  alpha <- rep(p$ribbon_alpha %||% .42, nrow(input))
  if (!is.null(p$ribbon_alpha_by)) {
    av <- as.numeric(input[[p$ribbon_alpha_by]][valid])
    alpha_range <- p$ribbon_alpha_range %||% c(.15, .9)
    span <- range(av, na.rm = TRUE)
    normalized <- if (length(av) > 1L && diff(span) > 0) {
      (av - span[1L]) / diff(span)
    } else rep(.5, length(av))
    alpha[valid] <- alpha[valid] *
      (alpha_range[1L] + diff(alpha_range) * normalized)
  }
  discrete_values <- function(values, supplied, defaults) {
    levels <- unique(values)
    if (is.null(supplied)) return(setNames(defaults(length(levels)), levels))
    if (is.null(names(supplied))) {
      if (!length(supplied) %in% c(1L, length(levels))) {
        ggchord_stop("Ribbon style values must have length 1 or match their categories")
      }
      return(setNames(rep_len(supplied, length(levels)), levels))
    }
    unknown <- setdiff(names(supplied), levels)
    if (length(unknown)) ggchord_stop("Ribbon style values contain unknown categories")
    out <- setNames(defaults(length(levels)), levels)
    out[names(supplied)] <- supplied
    out
  }
  outline_map <- if (!is.null(p$ribbon_outline_by)) discrete_values(
    as.character(input[[p$ribbon_outline_by]][valid]),
    p$ribbon_outline_colors, chord_default_palette
  ) else NULL
  linetype_map <- if (!is.null(p$ribbon_linetype_by)) discrete_values(
    as.character(input[[p$ribbon_linetype_by]][valid]), p$ribbon_linetypes,
    function(n) rep_len(c("solid", "dashed", "dotted", "dotdash",
      "longdash", "twodash"), n)
  ) else NULL
  obstacle_index <- ggchord_obstacle_index(p$ribbon_obstacles, p$link_avoid)
  nv <- length(valid)
  x_list <- vector("list", nv); y_list <- vector("list", nv); n_pts <- integer(nv)
  v_src <- integer(nv); v_alpha <- numeric(nv); v_outline <- character(nv)
  v_lt <- character(nv); v_dir <- character(nv); v_adj <- logical(nv)
  v_qn <- integer(nv); v_sn <- integer(nv); v_qgap <- numeric(nv); v_sgap <- numeric(nv)
  v_extra <- if (identical(scheme, "identity_pct") || identical(scheme, "value")) numeric(nv) else character(nv)
  q_ids <- as.character(input$seq_id); s_ids <- as.character(input$seq_id2)
  src_col <- input$.ggchord_source_row
  rel_dir_col <- input$.ggchord_relative_direction
  adj_col <- input$.ggchord_adjacent
  id_pct_col <- input$identity_pct
  color_by_col <- if (identical(scheme, "value")) as.numeric(input[[p$ribbon_color_by]]) else NULL
  outline_by_col <- if (!is.null(outline_map)) as.character(input[[p$ribbon_outline_by]]) else NULL
  linetype_by_col <- if (!is.null(linetype_map)) as.character(input[[p$ribbon_linetype_by]]) else NULL
  along_mm <- ggchord_units_per_mm(if (isTRUE(p$collinear_vertical)) "y" else "x")
  normal_mm <- p$ribbon_normal_mm
  route <- p$ribbon_ctrl_point
  is_route <- inherits(route, "ggchord_link_route")
  cfg <- if (is_route) route else list()
  loc_q <- cfg$location_type %||% c("start", "end")
  loc_s <- cfg$location_type2 %||% c("start", "end")
  gap_auto <- isTRUE(p$ribbon_gap_auto)
  defer_bend <- isTRUE(p$defer_connection_bend)
  col_radial <- isTRUE(p$collinear_radial)
  crossrow_styles <- isTRUE(p$collinear_crossrow_styles)
  q_flip_col <- input$.ggchord_q_flip
  s_flip_col <- input$.ggchord_s_flip
  for (j in seq_len(nv)) {
    i <- valid[j]
    q <- q_ids[i]; s <- s_ids[i]
    yq <- unname(ref$y[q]); ys <- unname(ref$y[s])
    direction_q <- sign(ys - yq)
    same_row <- yq == ys
    direction_s <- if (same_row) 1 else -direction_q
    if (same_row) direction_q <- 1
    src_i <- if (!is.null(src_col)) src_col[i] else i
    make_front <- function(id, start, end, direction, end_role, loc_type, y_id, flip = FALSE) {
      is_pt <- ggchord_cell_width(id, ref) == 0
      bounds <- ggchord_interval_front(start, end, loc_type, continuous = is_pt, flip = isTRUE(flip))
      front <- if (gap_auto) {
        gap_mm <- ggchord_endpoint_gap(p$ribbon_gap_mm, id, src_i)
        base <- ggchord_ribbon_base_gap(p$ribbon_clearance, id, direction, normal_mm, gap_mm)
        ggchord_connection_front(bounds, obstacle_index[[id]], direction, p$link_avoid,
          base, normal_mm, ggchord_collinear_scale(id, ref) * normal_mm / along_mm,
          gap_mm = gap_mm, strength = p$ribbon_avoid_strength)
      } else list(position = bounds, gap = rep(unname(p$ribbonGap[[id]]), 2L))
      x <- ggchord_collinear_x(front$position, id, ref)
      displacement <- p$ribbon_offset[[end_role]][[id]] %||% 0
      y <- y_id + direction * front$gap
      xy <- if (defer_bend) cbind(x = x, y = y) else
        ggchord_bend_front(id, x, y, ref, displacement, normal_mm, along_mm)
      list(xy = xy, gap = max(front$gap))
    }
    q_front <- make_front(q, input$start[i], input$end[i], direction_q, "query", loc_q, yq,
      flip = !is.null(q_flip_col) && isTRUE(q_flip_col[i]))
    s_front <- make_front(s, input$start2[i], input$end2[i], direction_s, "subject", loc_s, ys,
      flip = !is.null(s_flip_col) && isTRUE(s_flip_col[i]))
    q_xy <- q_front$xy; s_xy <- s_front$xy
    ggchord_collinear_check_gap(q, s, q_front$gap, s_front$gap, ref,
      "geom_link_ribbon()")
    outside <- ggchord_outside_controls(route, layout$sequence_layout, c(q, s),
      c(min(q_xy[, 1L]), q_xy[1L, 2L]), c(min(s_xy[, 1L]), s_xy[1L, 2L]))
    edge_spec <- function(index, control_edge) {
      from <- q_xy[index[1L], ]; to <- s_xy[index[2L], ]
      # Distinct spokes share only a temporary linear origin, not a row.
      if (same_row && (!col_radial || identical(q, s))) {
        if (identical(route$route, "straight"))
          ggchord_stop("geom_link_ribbon(): a same-row ribbon requires a curved route")
        rise <- abs(to[1L] - from[1L]) * (route$curvature %||% .5)
        return(list(from = from, to = to, c1 = from + c(0, rise), c2 = to + c(0, rise), straight = FALSE))
      }
      if (is_route) {
        if (route$route == "straight")
          return(list(from = from, to = to, c1 = from, c2 = to, straight = TRUE))
        bend <- ggchord_connection_bend(route) * (to[2L] - from[2L])
        cp <- outside %||% list(c(from[1L], from[2L] + bend),
          c(to[1L], to[2L] - bend))
      } else cp <- ggchord_collinear_controls(from, to, route, i, edge = control_edge)
      list(from = from, to = to, c1 = cp[[1L]], c2 = cp[[2L]], straight = FALSE)
    }
    e1_spec <- edge_spec(c(1L, 1L), 1L)
    e2_spec <- edge_spec(c(nrow(q_xy), nrow(s_xy)), 2L)
    n_edge <- max(
      if (e1_spec$straight) 2L else bezier_edge_n(e1_spec$from, e1_spec$to, e1_spec$c1, e1_spec$c2, 50L),
      if (e2_spec$straight) 2L else bezier_edge_n(e2_spec$from, e2_spec$to, e2_spec$c1, e2_spec$c2, 50L)
    )
    first_edge <- bezier_pts_fixed(e1_spec$from, e1_spec$to, e1_spec$c1, e1_spec$c2, n_edge)
    last_edge <- bezier_pts_fixed(e2_spec$from, e2_spec$to, e2_spec$c1, e2_spec$c2, n_edge)
    xy <- rbind(q_xy, last_edge, s_xy[nrow(s_xy):1L, , drop = FALSE],
      first_edge[nrow(first_edge):1L, , drop = FALSE])
    biological_direction <- rel_dir_col[i]
    opacity <- alpha[i]
    if (identical(p$ribbon_direction, "alpha") && biological_direction != "unknown") {
      opacity <- opacity * p$ribbon_direction_alpha[biological_direction]
    }
    outline <- if (!is.null(outline_map)) {
      outline_map[outline_by_col[i]]
    } else if (identical(p$ribbon_direction, "outline")) {
      p$ribbon_direction_colors[biological_direction]
    } else "black"
    linetype <- if (!is.null(linetype_map)) {
      linetype_map[linetype_by_col[i]]
    } else if (identical(p$ribbon_direction, "linetype")) {
      p$ribbon_direction_linetypes[biological_direction]
    } else if (same_row || !crossrow_styles ||
        isTRUE(adj_col[i])) "solid" else "dashed"
    x_list[[j]] <- xy[, 1L]; y_list[[j]] <- xy[, 2L]; n_pts[j] <- nrow(xy)
    v_src[j] <- src_i
    v_alpha[j] <- unname(opacity)
    v_outline[j] <- unname(outline)
    v_lt[j] <- unname(linetype)
    v_dir[j] <- biological_direction
    v_adj[j] <- isTRUE(adj_col[i])
    v_qn[j] <- nrow(q_xy); v_sn[j] <- nrow(s_xy)
    v_qgap[j] <- q_front$gap; v_sgap[j] <- s_front$gap
    if (identical(scheme, "identity_pct")) {
      v_extra[j] <- if (!is.null(id_pct_col)) id_pct_col[i] else NA_real_
    } else if (identical(scheme, "value")) {
      v_extra[j] <- color_by_col[i]
    } else {
      v_extra[j] <- unname(switch(scheme,
        single = p$ribbon_colors[[1L]],
        query = p$ribbon_colors[q], subject = p$ribbon_colors[s]))
    }
  }
  cols <- list(
    x = unlist(x_list, use.names = FALSE),
    y = unlist(y_list, use.names = FALSE),
    group = rep(seq_len(nv), n_pts),
    source_row = rep(v_src, n_pts),
    alpha = rep(v_alpha, n_pts),
    outline_col = rep(v_outline, n_pts),
    linetype_val = rep(v_lt, n_pts),
    direction = rep(v_dir, n_pts),
    .ggchord_adjacent = rep(v_adj, n_pts),
    .q_n = rep(v_qn, n_pts),
    .s_n = rep(v_sn, n_pts),
    q_gap = rep(v_qgap, n_pts),
    s_gap = rep(v_sgap, n_pts)
  )
  if (identical(scheme, "identity_pct")) {
    cols$identity_pct <- rep(v_extra, n_pts)
  } else if (identical(scheme, "value")) {
    cols$value <- rep(v_extra, n_pts)
  } else {
    cols$fill <- rep(v_extra, n_pts)
  }
  list2DF(cols)
}

ggchord_collinear_link_geometry <- function(data, params, layout, rows,
                                            anchor_registry = NULL,
                                            anchor_inputs = NULL) {
  ref <- layout$sequence_reference
  if (isTRUE(params$route$explicit_side) && any(
      ref$y[as.character(data$seq_id[rows])] != ref$y[as.character(data$seq_id2[rows])]))
    ggchord_stop("geom_link_line(): side and arc_scale require same-row arcs; separate cross-row links into another layer")
  gaps <- process_sequence_param(params$link_gap %||% .035,
    layout$seqs, "link_gap", .035)
  offsets <- ggchord_connection_offsets(params, layout$seqs, layout$display_instances,
    layout$complete_display_instances, layout$complete_reference_ids)
  # Point links are built before the final projection sets seq_axis.
  vertical <- identical(ref$normal_axis, "x")
  units <- ggchord_units_per_mm(if (vertical) "x" else "y")
  if (!is.numeric(gaps) || any(!is.finite(gaps))) {
    ggchord_stop("link_gap must contain finite numbers")
  }
  has_anchor1 <- !is.null(params$link_anchor_layer)
  has_anchor2 <- !is.null(params$link_anchor_layer2)
  same_anchor_layer <- identical(params$link_anchor_layer, params$link_anchor_layer2)
  pieces <- lapply(rows, function(i) {
    q_id <- as.character(data$seq_id[i]); s_id <- as.character(data$seq_id2[i])
    endpoint <- function(id, pos, destination, end_role) {
      target_layer <- if (end_role == "query") params$link_anchor_layer else params$link_anchor_layer2
      type <- if (end_role == "query") params$route$location_type else params$route$location_type2
      if (!is.null(target_layer)) {
        anchor_mode <- if (end_role == "query") params$link_anchor else params$link_anchor2
        ak <- ggchord_extract_anchor_key(data, i, end_role)
        return(ggchord_resolve_layer_anchor(
          target_id = target_layer, sid = id, pos = pos,
          anchor = anchor_mode %||% "center", loc_type = type,
          anchor_key = ak$value, anchor_role = ak$role, layout = layout,
          anchor_registry = anchor_registry, anchor_inputs = anchor_inputs,
          offset_mm = offsets[[end_role]][[id]]
        ))
      }
      direction <- sign(ref$y[destination] - ref$y[id])
      gap <- unname(gaps[[id]])
      if (is.null(params$link_gap)) gap <- min(gap,
        abs(unname(ref$y[destination] - ref$y[id])) * .2)
      proj_pos <- ggchord_project_pos(pos, id, ref, type %||% "center")
      if (is.null(params$link_gap)) gap <- ggchord_collinear_gap_profile(
        proj_pos, id, direction, layout$obstacles, params$link_avoid %||% "none", gap)
      x <- ggchord_collinear_x(proj_pos, id, ref)
      y <- unname(ref$y[id]) + direction * gap
      if (isTRUE(layout$defer_connection_bend)) c(x, y) else
        ggchord_bend_front(id, x, y, ref, offsets[[end_role]][[id]], units,
          ggchord_units_per_mm(if (vertical) "y" else "x"))[1L, ]
    }
    q <- endpoint(q_id, data$pos[i], s_id, "query")
    s <- endpoint(s_id, data$pos2[i], q_id, "subject")
    curvature <- ggchord_connection_bend(params$route)
    outside <- ggchord_outside_controls(params$route, layout$sequence_layout, c(q_id, s_id), q, s)
    same_row <- ref$y[q_id] == ref$y[s_id]
    cross_level_same_row <- same_row && (has_anchor1 || has_anchor2) &&
      !same_anchor_layer && !isTRUE(params$route$explicit_side) &&
      abs(q[2L] - s[2L]) > 1e-5
    controls <- if (same_row && !cross_level_same_row) {
      arc_sign <- if (identical(params$route$side, "negative")) -1 else 1
      span <- abs(q[1L] - s[1L])
      arc_scale <- params$route$arc_scale %||% "linear"
      seq_spans <- unname(ref$display_lens %||% ref$lens) *
        vapply(names(ref$lens), ggchord_collinear_scale, numeric(1), ref = ref)
      max_span <- max(seq_spans, 1e-6)
      # Unified power-law arc height: (span / max_span)^p * max_span * curvature
      # for p in {1 ("linear"), 0.5 ("sqrt"), 0 ("fixed")}; continuous at span == max_span.
      rise <- switch(arc_scale,
        sqrt = sqrt(span / max_span) * max_span * curvature,
        fixed = max_span * curvature,
        span * curvature)
      if ((has_anchor1 || has_anchor2) && abs(q[2L] - s[2L]) > 1e-5) {
        apex_y <- if (arc_sign > 0) max(q[2L], s[2L]) + rise else min(q[2L], s[2L]) - rise
        list(c(q[1L], apex_y), c(s[1L], apex_y))
      } else {
        list(q + c(0, arc_sign * rise), s + c(0, arc_sign * rise))
      }
    } else outside %||% list(c(q[1L], q[2L] + (s[2L] - q[2L]) * curvature),
      c(s[1L], s[2L] + (q[2L] - s[2L]) * curvature))
    xy <- if (identical(params$link_type, "straight")) rbind(q, s) else
      bezier_pts(q, s, controls[[1L]], controls[[2L]], n = 60L)
    data.frame(x = xy[, 1L], y = xy[, 2L], group = i, source_row = i,
      .component = "branch", stringsAsFactors = FALSE)
  })
  if (length(pieces)) do.call(rbind, pieces) else
    data.frame(x = numeric(), y = numeric(), group = integer(),
      source_row = integer(), .component = character())
}

ggchord_collinear_entity_obstacles <- function(layer, layout, input) {
  polygons <- layout$gene_polys
  if (is.null(input) || !nrow(input) || !nrow(polygons)) {
    return(ggchord_empty_obstacles())
  }
  ref <- layout$sequence_reference
  groups <- split(seq_len(nrow(polygons)), polygons$group)
  ng <- length(groups)
  px <- polygons$x; py <- polygons$y; psrc <- polygons$source_row
  in_seq <- as.character(input$seq_id)
  seq_id_v <- character(ng); start_v <- numeric(ng); end_v <- numeric(ng)
  side_v <- character(ng); nmin_v <- numeric(ng); nmax_v <- numeric(ng)
  stroke_v <- numeric(ng); prof_v <- vector("list", ng)
  lid <- layer$ggchord_layer_id
  for (gi in seq_len(ng)) {
    idx <- groups[[gi]]
    sr <- psrc[idx[1L]]
    id <- in_seq[sr]
    len_id <- unname(ref$lens[id])
    disp_len <- unname((ref$display_lens %||% ref$lens)[id])
    x_off <- unname(ref$x_offset[id] %||% 0)
    sc_id <- ggchord_collinear_scale(id, ref)
    local_x <- (px[idx] - x_off) / sc_id
    disp_pos <- if (ref$orientation[id] == 1) local_x else disp_len - local_x
    positions <- if (!is.null(ref$piecewise)) {
      ggchord_piecewise_inverse(disp_pos, id, ref$piecewise)
    } else disp_pos
    offsets <- py[idx] - unname(ref$y[id])
    low <- min(offsets); high <- max(offsets)
    seq_id_v[gi] <- id
    start_v[gi] <- max(0, min(positions))
    end_v[gi] <- min(len_id, max(positions))
    side_v[gi] <- if (low >= 0) "positive" else if (high <= 0) "negative" else "both"
    nmin_v[gi] <- low; nmax_v[gi] <- high
    stroke_v[gi] <- ggchord_ink_half_mm(layer, sr)
    prof_v[[gi]] <- ggchord_obstacle_profile(positions, offsets)
  }
  list2DF(list(
    seq_id = seq_id_v, start = start_v, end = end_v,
    side = side_v, normal_min = nmin_v, normal_max = nmax_v,
    priority = rep.int(1, ng), source_layer = rep.int(lid, ng),
    stroke_mm = stroke_v, profile = I(prof_v)
  ))
}

compute_collinear_layout <- function(...) {
  p <- list(...)
  seqs <- p$seqs; lens <- p$lens; n <- length(seqs)
  y <- setNames(if (n > 1L) c(0, -2 * cumsum(p$seq_gap[-n])) else 0,
    seqs)
  segment_table <- p$collinear_transform$table
  if ("row_index" %in% names(segment_table)) {
    first <- which(!duplicated(segment_table$row_index))
    rows <- length(first)
    gap <- p$seq_gap[first]
    for (i in unique(segment_table$row_index)) {
      values <- p$seq_gap[segment_table$row_index == i]
      if (length(unique(values)) > 1L) ggchord_stop(
        "coord_collinear(): windows in one display row require the same layout_sequences(gap)")
    }
    row_y <- if (rows > 1L) c(0, -2 * cumsum(gap[-rows])) else 0
    y <- setNames(row_y[segment_table$row_index], seqs)
  }
  if (isTRUE(p$collinear_right_normal)) y <- -y
  pw <- p$piecewise_map
  display_lens <- if (!is.null(pw)) {
    setNames(vapply(seqs, function(id) pw[[id]]$display_len, numeric(1)), seqs)
  } else lens
  dom <- p$domain_type %||% setNames(rep("cell", n), seqs)
  cw <- setNames(ifelse(ggchord_is_point_domain(unname(dom[seqs])), 0, 1), seqs)
  ref <- list(mode = "collinear", lens = lens, display_lens = display_lens,
    piecewise = pw, orientation = p$orientation,
    domain_type = dom, cell_width = cw,
    normal_axis = p$feature_normal_axis,
    x_scale = if (p$length_mode %in% c("equal", "group")) setNames(
      p$collinear_transform$table$units_per_position, seqs) else p$collinear_transform$table$units_per_position[1L], y = y,
    x_offset = p$collinear_transform$offset %||% setNames(rep(0, n), seqs),
    curvature = p$seq_curvature, span = setNames(segment_table$xmax - segment_table$xmin, seqs))
  seq_arcs <- setNames(lapply(seqs, function(id) {
    data.frame(x = ggchord_collinear_x(c(0, lens[[id]]), id, ref),
      y = unname(y[id]), seq_id = id, stringsAsFactors = FALSE)
  }), seqs)
  empty <- data.frame()
  layout <- list(
    sequence_reference = ref,
    domain_type = dom,
    piecewise_nonuniform = isTRUE(attr(pw, "nonuniform")),
    defer_connection_bend = p$defer_connection_bend,
    curved_backbone = any(ref$curvature != 0),
    sequence_layout = cbind(p$collinear_transform$table,
      order = seq_len(n), y = unname(y)),
    orientation_diagnostics = p$collinear_transform$diagnostics,
    seq_arcs = seq_arcs, ribbon_polys = NULL, link_lines = NULL,
    region_polys = empty, gene_polys = empty, gene_labels = empty,
    gene_label_segments = empty, gene_label_clip_units = NA_real_,
    seq_labels_df = empty, axis_lines = empty, axis_ticks = empty,
    text_units_per_inch = ggchord_device_units_per_inch(
      c(0, 2), range(y)),
    seq_colors = p$seq_colors, seq_labels = p$seq_labels, seqs = seqs,
    ribbon_color_scheme = p$ribbon_color_scheme,
    ribbon_colors = p$ribbon_colors, ribbon_alpha = p$ribbon_alpha,
    ribbon_color_by = p$ribbon_color_by,
    ribbon_color_limits = p$ribbon_color_limits,
    ribbon_color_breaks = p$ribbon_color_breaks,
    ribbon_color_name = p$ribbon_color_name,
    ribbon_use_outline = !is.null(p$ribbon_outline_by) ||
      identical(p$ribbon_direction, "outline"),
    ribbon_use_linetype = !is.null(p$ribbon_linetype_by) ||
      identical(p$ribbon_direction, "linetype"),
    feature_shape_pal = p$feature_shape_pal,
    feature_shape_order = p$feature_shape_order,
    gene_pal = NULL, gene_color_scheme = p$gene_color_scheme,
    final_gene_order = NULL, gene_label_show = p$gene_label_show,
    gene_label_size = p$gene_label_size, gene_label_layout = p$gene_label_layout,
    show_axis = p$show_axis, axisLabelOrientation = p$axisLabelOrientation,
    rotation = 0, n_sequences = n, circular = FALSE, collinear = TRUE
  )
  layout$ribbon_polys <- ggchord_collinear_ribbons(p, layout)
  layout <- ggchord_collinear_annotations(p, layout)
  layout$extremes <- get_plot_extremes(
    allRibbon = layout$ribbon_polys, seqArcs = layout$seq_arcs,
    axisLines = layout$axis_lines, axisTicks = layout$axis_ticks,
    gene_polys = layout$gene_polys, gene_arrows = layout$gene_labels,
    seq_labels = layout$seq_labels_df, show_axis = layout$show_axis)
  class(layout) <- "chord_layout"
  layout
}
