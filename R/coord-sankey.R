#' Project reference relationships onto two aligned sets of paths
#'
#' Use `curvature` to bend the paths. Automatic
#' tick labels follow the visible tangent, including at the endpoints.
#'
#' @inheritParams coord_collinear
#' @param column_gap Clearance between the mirrored query and subject columns in mm.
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
#'   coord_sankey(column_gap = 25)
coord_sankey <- function(axis = "y", ratio = NULL, xlim = NULL, ylim = NULL, expand = FALSE, clip = "on", fit = "geometry", ..., column_gap = NULL, curvature = NULL) {

  ggchord_check_argument_names(sys.call(), sys.function())
  if (length(list(...))) ggchord_stop("Unexpected coordinate argument")
  base <- coord_collinear(axis = axis, ratio = ratio, xlim = xlim, ylim = ylim,
    expand = expand, clip = clip, fit = fit)
  geometry_options <- list(column_gap = column_gap, curvature = curvature)
  ggproto("CoordSankey", base, ggchord_sankey = TRUE,
    sankey_self_links = TRUE, sankey_axis = axis, collinear_seq_axis = "sankey", geometry_options = geometry_options)
}

ggchord_sankey_points <- function(x, y, id, frames) {
  ggchord_path_transform(x, y, id, frames)
}

ggchord_project_sankey_data <- function(data, frames, id = NULL) {
  if (!is.data.frame(data) || !nrow(data)) return(data)
  ids <- data[["seq_id"]] %||% rep(id, nrow(data))
  if (!length(ids)) return(data)
  data <- ggchord_project_geometry_pairs(data, function(x, y)
    ggchord_sankey_points(x, y, ids, frames))
  angles <- intersect(c("angle", "text_angle", "label_angle"), names(data))
  if (isTRUE(attr(frames, "horizontal"))) return(data)
  for (field in angles) {
    angle <- data[[field]] * pi/180
    degrees <- atan2(-cos(angle), sin(angle)) * 180/pi
    above <- which(degrees > 90)
    degrees[above] <- degrees[above] - 180
    below <- which(degrees < -90)
    degrees[below] <- degrees[below] + 180
    data[[field]] <- degrees
  }
  data
}

# Keep the text on the tick side of the curve when its tangent crosses the
# vertical. Derive the normal in physical units since the panel can stretch
# the across-column and along-column dimensions independently.
ggchord_sankey_bent_ticks <- function(ticks, local, layout, horizontal) {
  ref <- layout$sequence_reference
  ids <- as.character(local$seq_id)
  rows <- which(unname(ref$curvature[ids]) != 0)
  if (!length(rows)) return(ticks)
  scale <- ggchord_annotation_metric(layout)
  slope <- ggchord_backbone_bend(local$x0[rows], ids[rows], ref, slope = TRUE)
  tangent <- if (horizontal) cbind(1 / scale[1L], slope / scale[2L]) else
    cbind(slope / scale[1L], -1 / scale[2L])
  tangent <- tangent / sqrt(rowSums(tangent^2))
  normal <- cbind(-tangent[, 2L], tangent[, 1L])
  read_xy <- function(x, y) sweep(as.matrix(ticks[rows, c(x, y), drop = FALSE]), 2L, scale, "/")
  root <- read_xy("x0", "y0")
  tip <- read_xy("x1", "y1")
  anchor <- read_xy("label_x", "label_y")
  text_direction <- anchor - root
  side <- sign(rowSums(normal * text_direction))
  side[side == 0] <- 1
  normal <- normal * side
  place <- function(distance) sweep(root + normal * distance, 2L, scale, "*")
  tip <- place(sqrt(rowSums((tip - root)^2)))
  anchor <- place(sqrt(rowSums(text_direction^2)))
  ticks[rows, c("x1", "y1")] <- tip
  ticks[rows, c("label_x", "label_y")] <- anchor

  orientation <- as.character(layout$axisLabelOrientation[ids[rows]])
  automatic <- orientation %in% c("parallel", "perpendicular")
  angle <- ticks$label_angle[rows] * pi / 180
  # An explicit angle is already in display degrees. For automatic labels,
  # rotate to the visible tangent and then make the reading direction upright.
  fixed <- suppressWarnings(as.numeric(orientation))
  explicit <- which(is.finite(fixed))
  angle[explicit] <- fixed[explicit] * pi / 180
  angle[which(orientation == "horizontal")] <- 0
  curve_angle <- atan2(tangent[, 2L], tangent[, 1L]) +
    ifelse(orientation %in% "perpendicular", pi / 2, 0)
  angle[automatic] <- (curve_angle[automatic] + pi / 2) %% pi - pi / 2
  ticks$label_angle[rows] <- angle * 180 / pi
  justification <- function(alignment) ifelse(abs(alignment) < 1e-8, .5, as.numeric(alignment < 0))
  ticks$label_hjust[rows] <- justification(rowSums(normal * cbind(cos(angle), sin(angle))))
  ticks$label_vjust[rows] <- justification(rowSums(normal * cbind(-sin(angle), cos(angle))))
  ticks
}

ggchord_sankey_route <- function(a, b, route, horizontal) {
  if (identical(route$route, "straight")) return(rbind(a, b))
  normal <- if (horizontal) 2L else 1L
  delta <- (b[normal] - a[normal]) * ggchord_connection_bend(route)
  first <- a; first[normal] <- first[normal] + delta
  second <- b; second[normal] <- second[normal] - delta
  bezier_pts(a, b, first, second, n = 50)
}

ggchord_sankey_label_limits <- function(plot, layout, resources) {
  context <- ggchord_render_context()
  if (!isTRUE(layout$sankey_projected) || !identical(context$status, "measured") ||
      !identical(plot$coordinates$fit, "labels") || !is.null(plot$coordinates$ratio))
    return(resources)
  axis <- if (identical(plot$coordinates$sankey_axis, "y")) "x" else "y"
  if (!is.null(plot$coordinates[[paste0("user_", axis, "lim")]])) return(resources)
  at <- match(axis, c("x", "y"))
  metric <- resources$metrics[at]
  span <- context$panel_mm[at] / 25.4 * metric
  if (!is.finite(span)) return(resources)
  padding <- ggchord_adaptive_padding()[[axis]]
  usable <- if (span >= 1 + 2 * padding) span / (1 + 2 * padding) else span - 2 * padding
  if (usable <= 0) return(resources)
  # Fixed physical column spacing and two outward text blocks must jointly
  # fit across the measured panel. Symmetric budgets keep one mirrored label
  # layer from consuming all the other column's space before it can wrap.
  center <- mean(range(vapply(layout$seq_arcs, function(path)
    mean(range(path[[axis]])), numeric(1)))) / metric
  resources[[paste0(axis, "lim")]] <- center + c(-.5, .5) * usable / metric
  resources
}

ggchord_sankey_paths <- function(layout, plot, inputs = NULL) {
  if (isTRUE(layout$sankey_projected)) ggchord_stop("Reference already projected")
  instances <- layout$display_instances
  ref <- layout$sequence_reference
  tab <- layout$sequence_layout
  left <- which(instances$side == "left")
  span <- setNames(tab$xmax-tab$xmin, tab$seq_id)
  gaps <- if (length(left) > 1L) abs(diff(unname(ref$y[instances$key[left]]))) else numeric()
  top <- c(0, -cumsum(head(unname(span[instances$key[left]]), -1) + gaps))
  frames <- instances
  horizontal <- identical(plot$coordinates$sankey_axis, "x")
  attr(frames, "horizontal") <- horizontal
  frames$top <- rep(top, 2)
  across <- if (horizontal) 2L else 1L
  column_mm <- plot$coordinates$sankey_column_gap_mm %||%
    ggchord_auto_spacing_mm(plot, across, 1L, .36, .68)
  gap <- column_mm * ggchord_layout_units_per_mm(across)
  frames$column_x <- ifelse(frames$side == "left", 0, gap)
  frames$normal_sign <- if (horizontal) -1 else 1
  frames$origin_x <- if (horizontal) -frames$top else frames$column_x
  frames$origin_y <- if (horizontal) -frames$column_x else frames$top
  frames$tx <- as.numeric(horizontal)
  frames$ty <- -as.numeric(!horizontal)
  frames$nx <- as.numeric(!horizontal)
  frames$ny <- as.numeric(horizontal)
  facing <- setNames(ifelse(frames$side == "left", 1, -1) * frames$normal_sign,
    frames$key)
  frames$source_y <- unname(ref$y[frames$key])
  frames$axis_min <- tab$xmin[match(frames$key,tab$seq_id)]
  normal_mm <- ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates))
  source <- layout
  emit <- function(owner, component, d) {
    layout <- source
    if (!component %in% c("ribbon", "link")) {
      projected <- ggchord_project_sankey_data(d,frames)
      if (!horizontal && component == "seq_label" && is.data.frame(projected) && nrow(projected)) {
        automatic <- !(projected$.ggchord_vjust_explicit %||% rep(FALSE, nrow(projected)))
        # Projection changes a left-of-row name into an above-column name.
        # Anchor its lower edge there, clear of the first coordinate tick.
        projected$vjust[automatic] <- 0
      }
      return(list(data = projected))
    }
    input <- inputs[[owner]][[component]]
    if (!nrow(d) || is.null(input)) return(list(data = d))
    if (component == "ribbon" && NROW(input))
      input <- ggchord_orient_link_endpoints(input)
    layer <- plot$layers[[which(vapply(plot$layers,function(l) identical(l$ggchord_layer_id,owner),logical(1)))[1]]]
    params <- layer$ggchord_params
    if (!identical(params$link_branch %||% "none", "none"))
      ggchord_stop("coord_sankey(): route = 'shared' is unsupported; use route = 'curve'")
    configured_gap <- params$ribbon_gap %||% params$link_gap
    gaps_by_id <- process_sequence_param(configured_gap %||% .035, layout$seqs, "link_gap", .035)
    mapping <- if (isTRUE(layer$inherit.aes)) plot$mapping else NULL
    ribbon_gap_mm <- ggchord_ribbon_gap_mm(params, layout$seqs, layer, mapping)
    along_mm <- ggchord_units_per_mm(if (horizontal) "x" else "y")
    avoid <- if (is.null(configured_gap)) params$link_avoid %||% "none" else "none"
    obstacles <- ggchord_obstacle_index(layout$obstacles, avoid)
    offsets <- ggchord_connection_offsets(params, layout$seqs, layout$display_instances,
      layout$complete_display_instances, layout$complete_reference_ids)
    front <- function(id, bounds, samples, end_role) {
      direction <- facing[[id]]
      endpoint_gap <- ggchord_endpoint_gap(ribbon_gap_mm, id, i)
      base <- if (is.null(configured_gap))
        ggchord_ribbon_base_gap(layout$ribbon_clearance, id, direction, normal_mm,
          endpoint_gap) else
        gaps_by_id[[id]]
      gap_mm <- if (component == "ribbon") endpoint_gap else .30
      profile <- ggchord_connection_front(bounds, obstacles[[id]], direction, avoid,
        base, normal_mm, ggchord_collinear_scale(id, ref) * normal_mm / along_mm,
        n = samples, gap_mm = gap_mm, strength = params$avoid_strength %||% .5)
      xy <- ggchord_bend_front(id, ggchord_collinear_x(profile$position, id, ref),
        unname(ref$y[id]) + direction * profile$gap, ref,
        offsets[[end_role]][[id]], normal_mm, along_mm)
      ggchord_sankey_points(xy[, 1L], xy[, 2L], id, frames)
    }
    n_in <- nrow(input)
    first_pos <- match(seq_len(n_in), d$source_row)
    present <- which(!is.na(first_pos))
    if (!length(present)) return(list(data = d[FALSE, , drop = FALSE]))
    n_p <- length(present)
    x_list <- vector("list", n_p)
    y_list <- vector("list", n_p)
    lens <- integer(n_p)
    tpl_idx <- first_pos[present]
    grp_vals <- present
    qn_vals <- integer(n_p)
    sn_vals <- integer(n_p)
    q_ids <- as.character(input$seq_id)
    s_ids <- as.character(input$seq_id2)
    is_rib <- identical(component, "ribbon")
    q_flip_col <- input$.ggchord_q_flip
    s_flip_col <- input$.ggchord_s_flip
    for (k in seq_len(n_p)) {
      i <- present[k]
      q <- q_ids[i]; s <- s_ids[i]
      q_pt <- ggchord_cell_width(q, ref) == 0
      s_pt <- ggchord_cell_width(s, ref) == 0
      if (is_rib) {
        qxy <- front(q, ggchord_interval_front(input$start[i], input$end[i], params$route$location_type %||% c("start", "end"),
          continuous = q_pt, flip = !is.null(q_flip_col) && isTRUE(q_flip_col[i])), 2L, "query")
        sxy <- front(s, ggchord_interval_front(input$start2[i], input$end2[i], params$route$location_type2 %||% c("start", "end"),
          continuous = s_pt, flip = !is.null(s_flip_col) && isTRUE(s_flip_col[i])), 2L, "subject")
        a <- ggchord_sankey_route(qxy[1L, ], sxy[1L, ], params$route, horizontal)
        b <- ggchord_sankey_route(qxy[nrow(qxy), ], sxy[nrow(sxy), ], params$route, horizontal)
        xy <- rbind(qxy, b, sxy[nrow(sxy):1L, , drop = FALSE], a[nrow(a):1L, , drop = FALSE])
        qn_vals[k] <- nrow(qxy)
        sn_vals[k] <- nrow(sxy)
      } else {
        a <- front(q, rep(ggchord_cell_edge(input$pos[i], params$route$location_type %||% "center", continuous = q_pt), 2L), 1L, "query")[1L, ]
        b <- front(s, rep(ggchord_cell_edge(input$pos2[i], params$route$location_type2 %||% "center", continuous = s_pt), 2L), 1L, "subject")[1L, ]
        xy <- ggchord_sankey_route(a, b, params$route, horizontal)
      }
      x_list[[k]] <- xy[, 1L]
      y_list[[k]] <- xy[, 2L]
      lens[k] <- nrow(xy)
    }
    out <- d[rep(tpl_idx, lens), , drop = FALSE]
    rownames(out) <- NULL
    out$x <- unlist(x_list, use.names = FALSE)
    out$y <- unlist(y_list, use.names = FALSE)
    out$group <- rep(grp_vals, lens)
    out$.ggchord_adjacent <- TRUE
    out$linetype_val <- "solid"
    if (is_rib) {
      out$.q_n <- rep(qn_vals, lens)
      out$.s_n <- rep(sn_vals, lens)
    }
    list(data = out)
  }
  layout$seq_arcs <- lapply(layout$seq_arcs,ggchord_project_sankey_data,frames=frames)
  local_ticks <- layout$axis_ticks
  for (field in c("axis_lines", "axis_ticks", "track_axes"))
    layout[[field]] <- ggchord_project_sankey_data(layout[[field]],frames)
  if (isTRUE(layout$curved_backbone) && NROW(local_ticks))
    layout$axis_ticks <- ggchord_sankey_bent_ticks(layout$axis_ticks, local_ticks, layout, horizontal)
  tab$axis_min <- tab$xmin; tab$axis_max <- tab$xmax
  at <- match(tab$seq_id,frames$key)
  if (horizontal) {
    tab$xmin <- -frames$top[at]; tab$xmax <- tab$xmin + unname(span[tab$seq_id])
    tab$ymin <- tab$ymax <- -frames$column_x[at]; tab$y <- tab$ymin
  } else {
    tab$ymax <- frames$top[at]; tab$ymin <- tab$ymax - unname(span[tab$seq_id])
    tab$xmin <- tab$xmax <- frames$column_x[at]; tab$y <- (tab$ymax+tab$ymin)/2
  }
  if (isTRUE(layout$curved_backbone)) {
    tab$xmin <- vapply(layout$seq_arcs[tab$seq_id], function(d) min(d$x), numeric(1))
    tab$xmax <- vapply(layout$seq_arcs[tab$seq_id], function(d) max(d$x), numeric(1))
    tab$ymin <- vapply(layout$seq_arcs[tab$seq_id], function(d) min(d$y), numeric(1))
    tab$ymax <- vapply(layout$seq_arcs[tab$seq_id], function(d) max(d$y), numeric(1))
  }
  layout$sequence_layout <- tab
  layout$sankey_frames <- frames
  layout$seq_axis <- if (horizontal) "horizontal" else "vertical"
  layout$sankey_projected <- TRUE
  list(reference = layout, emit = emit)
}
