#' Project references along radial spokes
#'
#' Use `curvature` to bend the spokes.
#'
#' @inheritParams coord_chord
#' @param inner_radius Inner radial clearance around the centre.
#' @return A coordinate system for a ggchord plot.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = links
#'   ) +
#'   coord_spokes(start_angle = 90, inner_radius = 0.3)
coord_spokes <- function(start_angle = 0, direction = "clockwise", xlim = NULL, ylim = NULL, expand = FALSE, clip = "on", fit = "geometry", ..., inner_radius = NULL, curvature = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("Unexpected coordinate argument")
  direction <- ggchord_coord_direction(start_angle, direction)
  base <- coord_collinear(ratio = 1, xlim = xlim, ylim = ylim,
    expand = expand, clip = clip, fit = fit)
  geometry_options <- list(inner_radius = inner_radius, curvature = curvature)
  ggproto("CoordSpokes", base, ggchord_radial = TRUE,
    radial_start_angle = (start_angle %% 360 + 90) %% 360,
    radial_clockwise = direction == "clockwise", geometry_options = geometry_options)
}

# An isometry per source frame: along-axis distances and physical band widths
# retain their units. Projection never rotates/rewrites the source tables.
ggchord_radial_points <- function(x, y, ids, frames) {
  ggchord_path_transform(x, y, ids, frames)
}

ggchord_project_radial_data <- function(data, frames, id = NULL, fixed_angle = FALSE) {
  if (!is.data.frame(data) || !nrow(data)) return(data)
  ids <- data[["seq_id"]] %||% rep(id, nrow(data))
  if (!length(ids)) return(data)
  data <- ggchord_project_geometry_pairs(data, function(x, y)
    ggchord_radial_points(x, y, ids, frames))
  if (fixed_angle) return(data)
  at <- match(ids, frames$key)
  for (field in intersect(c("angle", "text_angle", "label_angle"), names(data))) {
    angle <- data[[field]] * pi / 180 + frames$theta[at]
    value <- atan2(sin(angle) * frames$ratio[at], cos(angle)) * 180 / pi
    flipped <- which(value > 90 | value < -90)
    above <- which(value > 90)
    value[above] <- value[above] - 180
    below <- which(value < -90)
    value[below] <- value[below] + 180
    data[[field]] <- value
    # Flipping the baseline requires reflecting both justifications as well.
    prefix <- if (field == "label_angle") "label_" else ""
    for (just in if (field != "angle" || !"text_angle" %in% names(data)) paste0(prefix, c("hjust", "vjust")) else character())
      if (just %in% names(data) && is.numeric(data[[just]]))
        data[[just]][flipped] <- 1 - data[[just]][flipped]
  }
  data
}

# Polar interpolation keeps the default connection out of the central hole.
# Endpoint r is interpolated smoothly, so the curve meets each front along
# its local normal, including the two-spoke semicircular channel.
ggchord_radial_fraction <- function(t, curvature) {
  (1 - curvature) * t + curvature * (3 * t^2 - 2 * t^3)
}

ggchord_radial_edge <- function(a, b, delta, controls = NULL, n = 50L, bulge = 0,
    curvature = 1) {
  if (!is.null(controls)) return(bezier_pts(a, b, controls[[1]], controls[[2]], n = n))
  t <- seq(0, 1, length.out = n)
  ra <- sqrt(sum(a^2)); rb <- sqrt(sum(b^2))
  aa <- atan2(a[2], a[1]); ab <- atan2(b[2], b[1])
  change <- (ab - aa + pi) %% (2 * pi) - pi
  # Choose the declared channel, not the opposite semicircle in N=2.
  if (delta > 0 && change < 0) change <- change + 2 * pi
  if (delta < 0 && change > 0) change <- change - 2 * pi
  r <- ra + (rb - ra) * ggchord_radial_fraction(t, curvature)
  if (bulge != 0) r <- r + bulge * 16 * t^2 * (1 - t)^2
  angle <- aa + change * t
  cbind(x = r * cos(angle), y = r * sin(angle))
}

ggchord_radial_route <- function(a, b, delta, route, bulge) {
  if (identical(route$route, "straight"))
    return(rbind(a, b))
  if (abs(delta) < 1e-10) {
    tangent <- a + b
    normal <- c(-tangent[2L], tangent[1L]) / max(sqrt(sum(tangent^2)), 1e-10)
    displacement <- normal * sqrt(sum((b - a)^2)) * (route$curvature %||% .5)
    return(bezier_pts(a, b, a + displacement, b + displacement, n = 50))
  }
  # Blend chord and arc only in unoccupied channels. An outside route must
  # retain the angular path on which its spoke clearance was measured.
  if (bulge > 0) return(ggchord_radial_edge(a, b, delta, bulge = bulge,
    curvature = route$curvature))
  path <- ggchord_radial_edge(a, b, delta)
  weights <- seq(0, 1, length.out = nrow(path))
  straight <- outer(1 - weights, a) + outer(weights, b)
  curvature <- route$curvature %||% .5
  path * curvature + straight * (1 - curvature)
}

ggchord_radial_connections <- function(d, input, params, component, layout, frames,
    ribbon_gap_mm = ggchord_ribbon_gap_mm(params, layout$seqs)) {
  if (!is.data.frame(d) || !nrow(d) || is.null(input)) return(d)
  if (!identical(params$link_branch %||% "none", "none"))
    ggchord_stop("coord_spokes(): route = 'shared' is unsupported; use route = 'curve'")
  ref <- layout$sequence_reference
  configured <- params$ribbon_gap %||% params$link_gap
  gaps <- process_sequence_param(configured %||% .035, layout$seqs, "link_gap", .035)
  offsets <- ggchord_connection_offsets(params, layout$seqs, layout$display_instances,
    layout$complete_display_instances, layout$complete_reference_ids)
  if (component == "ribbon" && NROW(input))
    input <- ggchord_orient_link_endpoints(input)
  avoid <- if (is.null(configured)) params$link_avoid %||% "none" else "none"
  obstacles <- ggchord_obstacle_index(layout$obstacles, avoid)
  normal_mm <- ggchord_units_per_mm()
  u_rows <- unique(d$source_row)
  first_pos <- match(u_rows, d$source_row)
  n_p <- length(u_rows)
  x_list <- vector("list", n_p); y_list <- vector("list", n_p)
  lens <- integer(n_p); adj_vals <- logical(n_p)
  lt_vals <- character(n_p); qn_vals <- integer(n_p); sn_vals <- integer(n_p)
  is_rib <- identical(component, "ribbon")
  if (is_rib) {
    ep_q <- character(n_p); ep_s <- character(n_p)
    ep_st <- numeric(n_p); ep_en <- numeric(n_p); ep_st2 <- numeric(n_p); ep_en2 <- numeric(n_p)
    ep_qbs <- numeric(n_p); ep_qbe <- numeric(n_p); ep_sbs <- numeric(n_p); ep_sbe <- numeric(n_p)
    ep_qxs <- numeric(n_p); ep_qys <- numeric(n_p); ep_qxe <- numeric(n_p); ep_qye <- numeric(n_p)
    ep_sxs <- numeric(n_p); ep_sys <- numeric(n_p); ep_sxe <- numeric(n_p); ep_sye <- numeric(n_p)
    ep_delta <- numeric(n_p); ep_bulge <- numeric(n_p)
  }
  channels <- list()
  q_ids <- as.character(input$seq_id); s_ids <- as.character(input$seq_id2)
  count <- nrow(frames)
  route <- params$route
  for (k in seq_len(n_p)) {
    i <- u_rows[k]
    q <- q_ids[i]; s <- s_ids[i]
    qi <- match(q, frames$key); si <- match(s, frames$key)
    forward <- (si - qi) %% count
    adjacent <- forward %in% c(1L, count - 1L)
    # For two spokes, anchor the one physical channel to declared-order pair,
    # independent of input query/subject order. Reciprocal source rows survive.
    step <- if (forward <= count / 2) forward else forward - count
    if (count == 2L && qi != si) step <- if (qi < si) 1 else -1
    delta <- step * (if (isTRUE(layout$radial_clockwise)) -1 else 1) * 2 * pi / count
    normal_q <- sign(delta); normal_s <- -sign(delta)
    front <- function(id, start, end, sign, end_role, flip = FALSE) {
      is_pt <- ggchord_cell_width(id, ref) == 0
      min_pos <- if (is_pt) 0 else 1
      if (!is.numeric(start) || !is.numeric(end) || any(!is.finite(c(start, end))) ||
          any(c(start, end) < min_pos | c(start, end) > ref$lens[id]))
        ggchord_stop("coord_spokes(): endpoints must be finite and within sequence length")
      type <- if (end_role == "query") route$location_type else route$location_type2
      bounds <- if (is_rib) ggchord_interval_front(start, end, type %||% c("start", "end"), continuous = is_pt, flip = isTRUE(flip)) else
        ggchord_cell_edge(c(start, end), type %||% "center", continuous = is_pt)
      endpoint_gap <- ggchord_endpoint_gap(ribbon_gap_mm, id, i)
      base <- if (is.null(configured))
        ggchord_ribbon_base_gap(layout$ribbon_clearance, id, sign, normal_mm,
          endpoint_gap) else gaps[[id]]
      gap_mm <- if (is_rib) endpoint_gap else .30
      profile <- ggchord_connection_front(bounds, obstacles[[id]], sign, avoid,
        base, normal_mm, ggchord_collinear_scale(id, ref),
        n = if (is_rib) 2L else 1L,
        gap_mm = gap_mm, strength = params$avoid_strength %||% .5)
      pos <- profile$position
      gap <- profile$gap
      at <- match(id, frames$key)
      angle <- frames$theta[at]
      units <- ggchord_track_units(matrix(c(-sin(angle), cos(angle)), nrow = 1L), layout)
      xy <- ggchord_bend_front(id, ggchord_collinear_x(pos, id, ref),
        ref$y[id] + sign * gap, ref, offsets[[end_role]][[id]], units)
      r <- frames$inner[at] + xy[, 1L] - frames$axis_min[at]
      # Oversized fixed/automatic bands would invert the front or consume its
      # angular channel. Do not silently clamp the user's physical geometry.
      clearance <- abs(xy[, 2L] - ref$y[id])
      if (any(!is.finite(gap)) || any(gap < 0) ||
          (delta != 0 && any(atan2(clearance, r) >= abs(delta) * .45)))
        ggchord_stop("coord_spokes(): endpoint clearance does not fit its angular channel; increase inner_radius or reduce bands/gaps")
      ggchord_radial_points(xy[, 1L], xy[, 2L], id, frames)
    }
    if (is_rib) {
      qxy <- front(q, input$start[i], input$end[i], normal_q, "query",
        flip = !is.null(input$.ggchord_q_flip) && isTRUE(input$.ggchord_q_flip[i]))
      sxy <- front(s, input$start2[i], input$end2[i], normal_s, "subject",
        flip = !is.null(input$.ggchord_s_flip) && isTRUE(input$.ggchord_s_flip[i]))
    } else {
      qxy <- front(q, input$pos[i], input$pos[i], normal_q, "query")
      sxy <- front(s, input$pos2[i], input$pos2[i], normal_s, "subject")
    }
    bulge <- if (adjacent || delta == 0 || route$route == "straight") 0 else route$bulge
    if (bulge > 0) {
      # Clear the full intervening backbones, not merely their centre points.
      # Both ribbon edges must pass outside each spoke tip in this channel.
      tips <- frames$inner + layout$sequence_layout$xmax - layout$sequence_layout$xmin
      for (edge in c("start", "end")) {
        q_edge <- if (edge == "start") 1L else nrow(qxy)
        s_edge <- if (edge == "start") 1L else nrow(sxy)
        qa <- atan2(qxy[q_edge, 2], qxy[q_edge, 1])
        sa <- atan2(sxy[s_edge, 2], sxy[s_edge, 1])
        turn <- (sa - qa + pi) %% (2 * pi) - pi
        if (delta > 0 && turn < 0) turn <- turn + 2 * pi
        if (delta < 0 && turn > 0) turn <- turn - 2 * pi
        for (j in setdiff(seq_len(count), c(qi, si))) {
          offset <- (frames$theta[j] - qa) %% (2 * pi)
          if (turn < 0) offset <- offset - 2 * pi
          t <- offset / turn
          if (!is.finite(t) || t <= 0 || t >= 1) next
          ra <- sqrt(sum(qxy[q_edge, ]^2))
          rb <- sqrt(sum(sxy[s_edge, ]^2))
          radius <- ra + (rb - ra) * ggchord_radial_fraction(t, route$curvature)
          bulge <- max(bulge, (tips[j] + .12 - radius) / (16 * t^2 * (1 - t)^2))
        }
      }
      angle <- frames$theta[qi] + delta / 2
      channel <- paste(paste(sort(c(q, s)), collapse = ":"),
        sprintf("%.6f", atan2(sin(angle), cos(angle))))
      along <- seq(.25, .75, length.out = 11L)
      weight <- 16 * along^2 * (1 - along)^2
      qr <- sqrt(rowSums(qxy[c(1L, nrow(qxy)), , drop = FALSE]^2))
      sr <- sqrt(rowSums(sxy[c(1L, nrow(sxy)), , drop = FALSE]^2))
      edges <- vapply(seq_len(2L), function(k)
        qr[k] + (sr[k] - qr[k]) * ggchord_radial_fraction(along, route$curvature), numeric(length(along)))
      span <- cbind(pmin(edges[, 1], edges[, 2]), pmax(edges[, 1], edges[, 2])) + bulge * weight
      occupied <- channels[[channel]]
      if (length(occupied)) occupied <- occupied[order(vapply(occupied, function(x) mean(x[, 1]), numeric(1)))]
      if (length(occupied)) for (previous in occupied) {
        if (any(span[, 1] < previous[, 2] + .05 & span[, 2] > previous[, 1] - .05)) {
          shift <- max((previous[, 2] + .05 - span[, 1]) / weight)
          span <- span + shift * weight; bulge <- bulge + shift
        }
      }
      channels[[channel]] <- c(occupied, list(span))
    }
    if (is_rib) {
      a <- ggchord_radial_route(qxy[1, ], sxy[1, ], delta, route, bulge)
      b <- ggchord_radial_route(qxy[nrow(qxy), ], sxy[nrow(sxy), ], delta, route, bulge)
      xy <- rbind(qxy, b, sxy[nrow(sxy):1L, , drop = FALSE], a[nrow(a):1L, , drop = FALSE])
      lt_vals[k] <- if (adjacent || qi == si) "solid" else "dashed"
      qn_vals[k] <- nrow(qxy); sn_vals[k] <- nrow(sxy)
      ep_q[k] <- q; ep_s[k] <- s
      st1 <- input$start[i]; en1 <- input$end[i]; st2 <- input$start2[i]; en2 <- input$end2[i]
      ep_st[k] <- st1; ep_en[k] <- en1; ep_st2[k] <- st2; ep_en2[k] <- en2
      ep_qbs[k] <- if (st1 <= en1) st1 - 1 else st1
      ep_qbe[k] <- if (st1 <= en1) en1 else en1 - 1
      ep_sbs[k] <- if (st2 <= en2) st2 - 1 else st2
      ep_sbe[k] <- if (st2 <= en2) en2 else en2 - 1
      ep_qxs[k] <- qxy[1L, 1L]; ep_qys[k] <- qxy[1L, 2L]
      ep_qxe[k] <- qxy[nrow(qxy), 1L]; ep_qye[k] <- qxy[nrow(qxy), 2L]
      ep_sxs[k] <- sxy[1L, 1L]; ep_sys[k] <- sxy[1L, 2L]
      ep_sxe[k] <- sxy[nrow(sxy), 1L]; ep_sye[k] <- sxy[nrow(sxy), 2L]
      ep_delta[k] <- delta; ep_bulge[k] <- bulge
    } else {
      xy <- ggchord_radial_route(qxy[1L, ], sxy[1L, ], delta, route, bulge)
    }
    x_list[[k]] <- xy[, 1L]; y_list[[k]] <- xy[, 2L]
    lens[k] <- nrow(xy)
    adj_vals[k] <- adjacent
  }
  out <- d[rep(first_pos, lens), , drop = FALSE]
  rownames(out) <- NULL
  out$x <- unlist(x_list, use.names = FALSE)
  out$y <- unlist(y_list, use.names = FALSE)
  out$group <- rep(u_rows, lens)
  out$.ggchord_adjacent <- rep(adj_vals, lens)
  if (is_rib) {
    out$linetype_val <- rep(lt_vals, lens)
    out$.q_n <- rep(qn_vals, lens)
    out$.s_n <- rep(sn_vals, lens)
    ep_df <- list2DF(list(
      source_row = u_rows, seq_id = ep_q, seq_id2 = ep_s,
      start = ep_st, end = ep_en, start2 = ep_st2, end2 = ep_en2,
      qboundary_start = ep_qbs, qboundary_end = ep_qbe,
      sboundary_start = ep_sbs, sboundary_end = ep_sbe,
      qx_start = ep_qxs, qy_start = ep_qys, qx_end = ep_qxe, qy_end = ep_qye,
      sx_start = ep_sxs, sy_start = ep_sys, sx_end = ep_sxe, sy_end = ep_sye,
      adjacent = adj_vals, channel_angle = ep_delta, route_bulge = ep_bulge
    ))
  } else ep_df <- NULL
  list(data = out, endpoints = ep_df)
}

ggchord_radial_inner <- function(layout, plot, frames) {
  if (!isTRUE(plot$coordinates$radial_inner_automatic)) return(frames$inner)
  # Reserve less than half of each adjacent angular channel to one spoke.
  # A wide feature contributes only where it is close enough to the centre.
  thetas <- sort(frames$theta %% (2 * pi))
  gaps <- if (length(thetas) > 1L) c(diff(thetas), thetas[1L] + 2 * pi - tail(thetas, 1L)) else 2 * pi
  min_gap <- min(gaps[gaps > 1e-9], 2 * pi / max(1L, nrow(frames)))
  tangent <- tan(.40 * min_gap)
  mm <- ggchord_units_per_mm()
  backbone <- layout$ribbon_clearance
  ribbons <- Filter(function(layer) identical(layer$ggchord_type, "ribbon"), plot$layers)
  ribbon_gaps <- vapply(ribbons, function(layer) {
    mapping <- if (isTRUE(layer$inherit.aes)) plot$mapping else NULL
    max(ggchord_ribbon_gap_mm(layer$ggchord_params, layout$seqs, layer, mapping))
  }, numeric(1))
  gap <- max(.15, ribbon_gaps)
  minimum <- (max(unlist(backbone, use.names = FALSE), .45) + gap) * mm / tangent
  ref <- layout$sequence_reference
  pieces <- lapply(layout$layer_geometry, function(owner) owner$gene_poly)
  for (poly in pieces) {
    if (!NROW(poly)) next
    at <- match(poly$seq_id, frames$key)
    along <- poly$x - frames$axis_min[at]
    across <- abs(poly$y - frames$source_y[at]) + max(.45, gap + .135) * mm
    minimum <- max(minimum, across / tangent - along, na.rm = TRUE)
  }
  tracks <- layout$track_obstacles
  if (NROW(tracks)) {
    id <- tracks$seq_id
    along <- pmin(ggchord_collinear_x(tracks$start, id, ref),
      ggchord_collinear_x(tracks$end, id, ref)) - frames$axis_min[match(id, frames$key)]
    across <- pmax(abs(tracks$normal_min), abs(tracks$normal_max)) + max(.45, gap) * mm
    minimum <- max(minimum, across / tangent - along, na.rm = TRUE)
  }
  max(frames$inner, minimum)
}

ggchord_radial_paths <- function(layout, plot, inputs = NULL) {
  if (isTRUE(layout$radial_projected)) ggchord_stop("Reference already projected")
  n <- length(layout$seqs)
  if (n < 2L) ggchord_stop("coord_spokes(): at least two displayed sequences are required")
  theta <- ggchord_spokes_angles(plot, layout$seqs)
  tab <- layout$sequence_layout
  frames <- data.frame(key = layout$seqs, theta = theta, tx = cos(theta), ty = sin(theta),
    nx = -sin(theta), ny = cos(theta), inner = plot$coordinates$radial_inner_radius,
    source_y = unname(layout$sequence_reference$y[layout$seqs]), axis_min = tab$xmin,
    ratio = plot$coordinates$ratio %||% 1)
  frames$inner[] <- ggchord_radial_inner(layout, plot, frames)
  frames$origin_x <- frames$inner * frames$tx
  frames$origin_y <- frames$inner * frames$ty
  layout$radial_clockwise <- plot$coordinates$radial_clockwise
  layout$radial_nonadjacent_bulge <- plot$coordinates$radial_nonadjacent_bulge %||% 0
  source <- layout
  emit <- function(owner, component, d) {
    layout <- source
    if (!component %in% c("ribbon", "link")) {
      layer <- plot$layers[[which(vapply(plot$layers, function(l) identical(l$ggchord_layer_id, owner), logical(1)))[1]]]
      params <- layer$ggchord_params
      if (component == "seq_label" && nrow(d)) {
        at <- match(d$seq_id, frames$key)
        d$text_x <- source$sequence_layout$xmax[at] + .08
        d$text_y <- frames$source_y[at]
        horizontal <- identical(params$seq_label_orientation, "horizontal")
        upright <- abs(frames$tx[at]) < .2
        if (is.null(params$seq_label_hjust)) d$hjust <- if (horizontal)
          ifelse(upright, .5, ifelse(frames$tx[at] > 0, 0, 1)) else 0
        if (is.null(params$seq_label_vjust)) d$vjust <- if (horizontal)
          ifelse(upright, ifelse(frames$ty[at] > 0, 0, 1), .5) else .5
      }
      fixed <- (identical(component, "domain_label") &&
        (identical(params$label_layout$orientation, "horizontal") ||
          identical(params$label_layout$orientation, "vertical") ||
          (identical(params$label_layout$orientation, "auto") &&
            !identical(params$label_layout$arrangement, "local")))) ||
        identical(params$seq_label_orientation, "horizontal") ||
        identical(params$gene_label_orientation, "horizontal") || !is.null(params$gene_label_rotation)
      projected <- ggchord_project_radial_data(d, frames, fixed_angle = fixed)
      return(list(data = projected))
    }
    if (!is.data.frame(d) || !nrow(d)) return(list(data = d))
    input <- inputs[[owner]][[component]]
    layer <- plot$layers[[which(vapply(plot$layers, function(l) identical(l$ggchord_layer_id, owner), logical(1)))[1]]]
    mapping <- if (isTRUE(layer$inherit.aes)) plot$mapping else NULL
    gap_mm <- ggchord_ribbon_gap_mm(layer$ggchord_params, layout$seqs, layer, mapping)
    result <- ggchord_radial_connections(d, input, layer$ggchord_params, component, layout,
      frames, gap_mm)
    if (!is.null(result$endpoints)) {
      result$endpoints$layer_id <- owner
      result$endpoints$source_hsp_id <- if ("source_hsp_id" %in% names(input))
        as.character(input$source_hsp_id[result$endpoints$source_row]) else NA_character_
    }
    result
  }
  layout$seq_arcs <- lapply(layout$seq_arcs, ggchord_project_radial_data, frames = frames)
  guide <- plot$scales$get_scales("seq_position")$ggchord_axis_guide
  axis_angle <- ggchord_seq_axis_settings(plot, guide)$text.orientation
  fixed_axis <- is.numeric(axis_angle) || identical(axis_angle, "horizontal")
  for (field in c("axis_lines", "axis_ticks", "track_axes"))
    layout[[field]] <- ggchord_project_radial_data(layout[[field]], frames,
      fixed_angle = field == "axis_ticks" && fixed_axis)
  tab$axis_min <- tab$xmin; tab$axis_max <- tab$xmax
  path <- layout$seq_arcs[tab$seq_id]
  tab$xmin <- vapply(path, function(d) min(d$x), numeric(1))
  tab$xmax <- vapply(path, function(d) max(d$x), numeric(1))
  tab$ymin <- vapply(path, function(d) min(d$y), numeric(1))
  tab$ymax <- vapply(path, function(d) max(d$y), numeric(1))
  tab$y <- (tab$ymin + tab$ymax) / 2
  tab$theta <- theta; tab$inner_radius <- frames$inner
  layout$sequence_layout <- tab
  layout$radial_frames <- frames
  layout$seq_axis <- "radial"; layout$radial_projected <- TRUE
  list(reference = layout, emit = emit)
}


ggchord_spokes_angles <- function(plot, ids) {
  n <- length(ids)
  groups <- plot$ggchord$sequence_layout$groups
  value <- plot$ggchord$sequence_layout$group_gap
  gap <- ggchord_group_boundary_gap(rep(0, n), groups$seq_group_id[match(ids, groups$key)],
    ggchord_layout_mm(value, "angular group_gap"), TRUE)
  if (sum(gap) >= 360) ggchord_stop("Group gaps leave no angle for spokes")
  step <- (360 - sum(gap)) / n + gap
  angle <- c(0, head(cumsum(step), -1L))
  setNames((plot$coordinates$radial_start_angle +
    (if (plot$coordinates$radial_clockwise) -1 else 1) * angle) * pi / 180, ids)
}
