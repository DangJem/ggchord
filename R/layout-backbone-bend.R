# Bend along a sequence-local frame before it is rotated or translated.
# A transverse displacement keeps the source coordinate and the endpoint
# positions fixed. Applying it to every offset preserves the track and
# feature clearances used by the connection routing code.
ggchord_backbone_bend <- function(x, id, ref, slope = FALSE) {
  span <- unname(ref$span[id])
  strength <- unname(ref$curvature[id])
  t <- (x - unname(ref$x_offset[id])) / span
  value <- if (slope) .4 * strength * (1 - 2 * t) else
    .4 * strength * span * t * (1 - t)
  value[is.finite(t) & (t < 0 | t > 1)] <- 0
  if (any(is.infinite(value))) ggchord_stop("Curvature produces non-finite coordinates")
  value
}

# Subdivide long edges in the original frame so polygons and paths follow
# the bend between their stored vertices. Keep metadata with its source row.
ggchord_bend_subdivide <- function(d, ref, closed = FALSE) {
  if (nrow(d) < 2L || !all(is.finite(d$x) & is.finite(d$y))) return(d)
  id <- as.character(d$seq_id[1L])
  if (!isTRUE(unname(ref$curvature[id]) != 0)) return(d)
  n <- nrow(d)
  ends <- if (closed) c(seq.int(2L, n), 1L) else seq.int(2L, n)
  starts <- seq_along(ends)
  pieces <- pmax(1, pmin(64, ceiling(abs(d$x[ends] - d$x[starts]) /
    ref$span[[id]] * 32 * sqrt(max(1, abs(ref$curvature[[id]]))))))
  edge <- rep(starts, pieces)
  fraction <- sequence(pieces, from = 0L) / pieces[edge]
  next_ <- ends[edge]
  out <- d[edge, , drop = FALSE]
  out$x <- (1 - fraction) * d$x[edge] + fraction * d$x[next_]
  out$y <- (1 - fraction) * d$y[edge] + fraction * d$y[next_]
  if (!closed) out <- rbind(out, d[n, , drop = FALSE])
  out
}

ggchord_bend_local_data <- function(d, ref, component) {
  if (!is.data.frame(d) || !nrow(d) || !"seq_id" %in% names(d)) return(d)
  path_components <- c("reference", "axis_lines", "seq", "gene_poly", "seq_region", "track")
  if (component %in% path_components && all(c("x", "y") %in% names(d))) {
    kind <- d$.component %||% rep("", nrow(d))
    strip <- d$group %||% seq_len(nrow(d))
    if (component %in% c("reference", "axis_lines")) strip <- d$seq_id
    key <- interaction(d$seq_id, strip, kind, drop = TRUE)
    by_path <- split(seq_len(nrow(d)), match(key, unique(key)))
    d <- do.call(rbind, lapply(by_path, function(rows) {
      shape <- kind[rows[1L]]
      if (component == "track" && !shape %in% c("track_line", "track_poly", "track_area_fill"))
        return(d[rows, , drop = FALSE])
      closed <- component == "seq_region" ||
        shape %in% c("polygon", "band", "track_poly", "track_area_fill")
      ggchord_bend_subdivide(d[rows, , drop = FALSE], ref, closed)
    }))
  }
  for (pair in list(c("x", "y"), c("x0", "y0"), c("x1", "y1"), c("xend", "yend"),
      c("text_x", "text_y"), c("label_x", "label_y"), c("anchor_x", "anchor_y"))) {
    if (!all(pair %in% names(d))) next
    at <- which(d$seq_id %in% names(ref$curvature) & is.finite(d[[pair[1L]]]))
    d[[pair[2L]]][at] <- d[[pair[2L]]][at] +
      ggchord_backbone_bend(d[[pair[1L]]][at], as.character(d$seq_id[at]), ref)
  }
  d
}

# Only the explicit position adjustment follows the physical normal. Bend
# and subdivide the original clearance profile before moving its vertices.
ggchord_bend_front <- function(id, x, y, ref, offset_mm, normal_mm, along_mm = normal_mm) {
  if (!isTRUE(unname(ref$curvature[id]) != 0))
    return(cbind(x = x, y = y + offset_mm * normal_mm))
  d <- ggchord_bend_subdivide(data.frame(x = x, y = y, seq_id = id), ref)
  y <- d$y + ggchord_backbone_bend(d$x, id, ref)
  if (offset_mm == 0) return(cbind(x = d$x, y = y))
  # In millimetres the tangent is proportional to (1, slope); rotating
  # toward the positive side gives (-slope, 1), even in a stretched panel.
  slope <- ggchord_backbone_bend(d$x, id, ref, slope = TRUE) * along_mm / normal_mm
  shift <- offset_mm / sqrt(1 + slope^2)
  cbind(x = d$x - slope * shift * along_mm, y = y + shift * normal_mm)
}

ggchord_bend_local_layout <- function(layout) {
  ref <- layout$sequence_reference
  for (owner in names(layout$layer_geometry)) {
    for (component in setdiff(names(layout$layer_geometry[[owner]]), c("ribbon", "link", "seq_scale"))) {
      d <- layout$layer_geometry[[owner]][[component]]
      layout$layer_geometry[[owner]][[component]] <- ggchord_bend_local_data(d, ref, component)
    }
  }
  layout$seq_arcs <- lapply(layout$seq_arcs, ggchord_bend_local_data, ref = ref, component = "reference")
  for (field in c("axis_lines", "axis_ticks", "gene_labels", "gene_label_segments",
      "seq_labels_df", "track_axes", "seq_breaks", "restriction_sites")) {
    layout[[field]] <- ggchord_bend_local_data(layout[[field]], ref, field)
  }
  ticks <- layout$axis_ticks
  if (NROW(ticks)) {
    orientation <- as.character(layout$axisLabelOrientation[as.character(ticks$seq_id)])
    at <- which(orientation %in% c("auto", "parallel", "perpendicular", "tangent"))
    slope <- ggchord_backbone_bend(ticks$label_x[at], as.character(ticks$seq_id[at]), ref, slope = TRUE)
    ticks$label_angle[at] <- (ticks$label_angle[at] + atan(slope) * 180 / pi + 90) %% 180 - 90
    layout$axis_ticks <- ticks
  }
  for (pair in list(c("gene_polys", "gene_poly"), c("region_polys", "seq_region"))) {
    layout[[pair[1L]]] <- ggchord_rbind_fill(lapply(layout$layer_geometry, `[[`, pair[2L])) %||% data.frame()
  }
  layout
}

# A ribbon is closed by its two sampled fronts and two connecting edges.
# In the shared along-axis interval their transverse order must not flip.
# Curve extrema alone are too pessimistic: compare at knots of the actual
# piecewise-linear fronts. Reversal affects traversal, not row identity.
ggchord_bent_front_residual <- function(x, y, q, s, side) {
  a <- x[q]; b <- x[s]; qa <- side * y[q]; sb <- side * y[s]
  if (min(qa) > max(sb)) return(Inf)
  lo <- max(min(a), min(b)); hi <- min(max(a), max(b))
  if (lo > hi) return(Inf)
  at <- unique(c(a[a >= lo & a <= hi], b[b >= lo & b <= hi]))
  project <- function(u, v, reduce) {
    if (length(unique(u)) == 1L) return(reduce(v))
    if (u[1L] > u[length(u)]) { u <- rev(u); v <- rev(v) }
    if (is.unsorted(u)) return(NA_real_)
    # Repeated stations can encode an abrupt shoulder. Use one-sided
    # interpolation between stations, but test the inward edge at a tie.
    out <- stats::approx(u, v, xout = at, ties = "ordered")$y
    for (t in unique(u[duplicated(u)])) out[at == t] <- reduce(v[u == t])
    out
  }
  min(project(a, qa, min) - project(b, sb, max))
}

# Run only after the panel has been fitted. A provisional scale may suggest
# a false collision. A pressure row is local to this render and panel.
ggchord_bent_ribbon_fit <- function(layout, context, layers, retry, previous) {
  panels <- layout$panel_references %||% list(layout)
  # Failure to certify clearance is not licence to change an endpoint,
  # narrow the user's gap, or abort a previously printable composition.
  unresolved <- function(reason) {
    warning(reason, call. = FALSE)
    NULL
  }
  targets <- previous %||% vector("list", length(panels))
  changed <- FALSE
  for (i in seq_along(panels)) {
    panel <- panels[[i]]
    if (!isTRUE(panel$curved_backbone) || isTRUE(panel$radial_projected) ||
        isTRUE(panel$sankey_projected)) next
    cc <- context$facet_contexts[[i]] %||% context
    axis <- if (identical(panel$seq_axis, "vertical")) 1L else 2L
    unit <- unname(cc$units_per_mm[axis])
    ref <- panel$sequence_reference
    slots <- unique(unname(ref$y))
    pitch <- abs(diff(slots)) / unit
    if (!length(pitch)) next
    row <- setNames(match(ref$y, slots), names(ref$y))
    add <- numeric(length(pitch)); active <- rep(FALSE, length(pitch))
    message <- NULL; worst <- Inf
    for (id in layers) {
      d <- layout$layer_geometry[[id]]$ribbon
      if (!NROW(d)) next
      use <- if (is.null(d$PANEL)) seq_len(nrow(d)) else which(as.integer(d$PANEL) == i)
      if (!length(use)) next
      along <- if (axis == 1L) d$y else d$x
      normal <- if (axis == 1L) d$x else d$y
      for (z in split(use, d$group[use])) {
        first <- z[1L]
        q <- as.character(d$seq_id[first]); s <- as.character(d$seq_id2[first])
        if (!all(c(q, s) %in% names(row)) || row[[q]] == row[[s]]) next
        nq <- d$.q_n[first]; ns <- d$.s_n[first]
        edge <- (length(z) - nq - ns) / 2
        if (length(edge) != 1L || !is.finite(edge) || edge < 0L ||
            edge != trunc(edge) || nq < 1L || ns < 1L)
          return(unresolved("geom_link_ribbon(): could not verify the sampled bent fronts; check the rendered ribbon."))
        side <- sign(ref$y[[q]] - ref$y[[s]])
        delta <- ggchord_bent_front_residual(along, normal, z[seq_len(nq)],
          z[nq + edge + seq_len(ns)], side) / unit
        if (is.na(delta))
          return(unresolved("geom_link_ribbon(): non-monotone bent front; check the rendered ribbon."))
        if (delta > 0) next
        if (delta < worst) {
          worst <- delta
          message <- sprintf(paste0("geom_link_ribbon(): panel %d, layer '%s', %s to %s: ",
            "bent ribbon fronts touch or reverse (minimum signed separation %.4f mm). "),
            i, id, q, s, delta)
        }
        at <- seq.int(min(row[[q]], row[[s]]), max(row[[q]], row[[s]]) - 1L)
        active[at] <- TRUE
        add[at] <- pmax(add[at], -delta / length(at))
      }
    }
    if (is.null(message)) next
    available <- unname(cc$panel_mm[axis]) - (cc$reference_spacing[[axis]]$outside %||% 0)
    free <- available - sum(pitch) - sum(add)
    if (!retry || !is.finite(free) || free <= 1e-6)
      return(unresolved(paste0(message,
        "Automatic row spacing could not separate these fronts. The ribbon may be folded. ",
        "Enlarge the transverse dimension or reduce inward curvature. The requested ribbon gap was not reduced.")))
    # Prefer 0.1 mm of positive width when possible. Never spend over half
    # the remaining measured budget on the numerical guard.
    add[active] <- add[active] + min(.1, .5 * free / sum(active))
    targets[[i]] <- setNames(c(pitch + add, tail(pitch, 1L))[row], names(row))
    changed <- TRUE
  }
  if (changed) targets
}
