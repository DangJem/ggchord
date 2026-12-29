# A point formed by averaging an avoided front can lie *inside* the feature.
# On straight references trim the decorative edges to the first station
# inside both facing support lines. Keep the stored interval fronts intact.
ggchord_tip_corridor <- function(a, b, query, subject, from, to, axis) {
  n <- nrow(a)
  raised <- function(front) nrow(front) > 2L && diff(range(front[, axis])) > 0
  if (!(from && raised(query)) && !(to && raised(subject))) return(NULL)
  cut <- function(front, idx) {
    if (!raised(front)) return(0)
    left <- a[idx, axis]
    right <- b[idx, axis]
    side <- sign(left[n] + right[n] - left[1L] - right[1L])
    if (!side) return(0)
    clearance <- pmin(side * left, side * right) - max(side * front[, axis])
    unsafe <- which(clearance < 0)
    if (!length(unsafe)) return(0)
    k <- tail(unsafe, 1L)
    if (k == n) return(NA_real_)
    k - 1L - clearance[k] / (clearance[k + 1L] - clearance[k])
  }
  first <- if (from) 1 + cut(query, seq_len(n)) else 1
  last <- if (to) n - cut(subject, n:1L) else n
  if (!is.finite(first) || !is.finite(last) || first >= last)
    ggchord_stop("geom_link_ribbon(): no clear tip corridor; increase row spacing or omit the tip")
  # Both edge vertices may already touch the safe line. Their midpoint,
  # not the sampling-density-weighted front mean, is still the right apex.
  if (first == 1 && last == n) return(list(a = a, b = b))
  keep <- seq_len(n)
  at <- c(first, keep[keep > first & keep < last], last)
  trim <- function(edge) cbind(x = approx(keep, edge[, 1L], xout = at)$y,
    y = approx(keep, edge[, 2L], xout = at)$y)
  list(a = trim(a), b = trim(b))
}

# Keep the projected interval fronts and compute tip decoration separately.
ggchord_ribbon_trace <- function(data, tip, tip_length, coord, panel, metric, front_axis = NULL) {
  if (!all(c("flow_qn", "flow_sn") %in% names(data))) return(NULL)
  nq <- as.integer(data$flow_qn[1L])
  ns <- as.integer(data$flow_sn[1L])
  ne <- (nrow(data) - nq - ns) / 2
  if (anyNA(c(nq, ns, ne)) || nq < 1 || ns < 1 || ne < 2 || ne != floor(ne)) return(NULL)
  xy <- as.matrix(data[c("x", "y")])
  query <- xy[seq_len(nq), , drop = FALSE]
  subject <- xy[nq + ne + seq_len(ns), , drop = FALSE]
  a <- xy[nrow(xy) - seq_len(ne) + 1L, , drop = FALSE]
  b <- xy[nq + seq_len(ne), , drop = FALSE]
  tips <- list()
  paint <- NULL
  from <- tip %in% c("from", "both") && !identical(data$.arrow_first[1L], FALSE)
  to <- tip %in% c("to", "both") && !identical(data$.arrow_last[1L], FALSE)
  if (from || to) {
    corridor <- if (!is.null(front_axis))
      ggchord_tip_corridor(a, b, query, subject, from, to, front_axis)
    if (!is.null(corridor)) {
      a <- corridor$a
      b <- corridor$b
    }
    center <- (a + b) / 2
    screen <- coord$transform(data.frame(x = center[, 1L], y = center[, 2L]), panel)
    arc <- c(0, cumsum(sqrt((diff(screen$x) * metric[1L])^2 +
      (diff(screen$y) * metric[2L])^2)))
    total <- tail(arc, 1)
    if (is.finite(total) && total > 0) {
      tip_span <- min(tip_length, total / 2)
      cuts <- c(if (from) tip_span, if (to) total - tip_span)
      samples <- sort(unique(c(arc, cuts)))
      resample <- function(edge) vapply(seq_len(2L), function(axis)
        approx(arc, edge[, axis], xout = samples, ties = "ordered")$y,
        numeric(length(samples)))
      a <- resample(a)
      b <- resample(b)
      # A shoulder subdivides an existing colour interval. Preserve the
      # original station weights and palette size, including on curved paths.
      if (length(samples) > length(arc) && all(diff(arc) > 0)) {
        t <- approx(arc, seq(0, 1, length.out = length(arc)),
          xout = samples, ties = "ordered")$y
        if (length(t) == nrow(a) && length(t) == nrow(b) && all(is.finite(t)) &&
            t[1L] == 0 && t[length(t)] == 1 && all(diff(t) > 0))
          paint <- list(t = t, count = length(arc))
      }
      add_tip <- function(front, at, distance, side) {
        cut <- if (side == "from") tail(at, 1L) else at[1L]
        marker <- if (is.null(corridor)) colMeans(front) else
          center[if (side == "from") 1L else nrow(center), ]
        a[at, ] <<- outer(1 - distance, a[cut, ]) + outer(distance, marker)
        b[at, ] <<- outer(1 - distance, b[cut, ]) + outer(distance, marker)
        tips[[side]] <<- rbind(a[at, , drop = FALSE], b[rev(at), , drop = FALSE])
      }
      if (from) {
        at <- which(samples <= tip_span)
        add_tip(query, at, 1 - samples[at] / tip_span, "from")
        query <- query[FALSE, , drop = FALSE]
      }
      if (to) {
        at <- which(samples >= total - tip_span)
        add_tip(subject, at, (samples[at] - (total - tip_span)) / tip_span, "to")
        subject <- subject[FALSE, , drop = FALSE]
      }
    }
  }
  trace <- list(polygon = rbind(query, b, subject, a[rev(seq_len(nrow(a))), , drop = FALSE]),
    edge1 = a, edge2 = b, tips = tips)
  if (!is.null(paint)) trace$paint <- paint
  trace
}

# A straight approach at both ends gives the same inflected profile to a
# free-standing mark and to a rotated or shortened mark in a composite key.
ggchord_legend_s_path <- function(from, to, straight = FALSE) {
  t <- seq(0, 1, length.out = 25L)
  span <- to - from
  primary <- if (abs(span[1L]) >= abs(span[2L])) c(span[1L], 0) else c(0, span[2L])
  lateral <- if (straight) t else t * t * (3 - 2 * t)
  sweep(outer(t, primary) + outer(lateral, span - primary), 2L, from, "+")
}

ggchord_ribbon_key_outline <- function(from, to, width, tip = NULL) {
  centre <- ggchord_legend_s_path(from, to)
  t <- seq(0, 1, length.out = nrow(centre))
  span <- to - from
  horizontal <- abs(span[1L]) >= abs(span[2L])
  half_width <- rep(width / 2, length(t))
  if (!is.null(tip) && tip %in% c("from", "both")) half_width <- half_width * pmin(1, t / .2)
  if (!is.null(tip) && tip %in% c("to", "both")) half_width <- half_width * pmin(1, (1 - t) / .2)
  offset <- outer(half_width, if (horizontal) c(0, 1) else c(1, 0))
  list(upper = centre - offset, lower = centre + offset, from = from, to = to)
}

ggchord_ribbon_key <- function(data, params, size) {
  opacity <- data$alpha %||% 1
  endpoints <- c(data$fill_from, data$fill_to)
  endpoints <- endpoints[!is.na(endpoints)]
  fill <- scales::alpha(data$fill %||% "grey70", opacity)
  if (isTRUE(params$flow) && length(endpoints)) {
    colours <- scales::alpha(endpoints, opacity)
    fill <- if (length(colours) == 2L && colours[1L] != colours[2L]) {
      grid::linearGradient(colours, x1 = .1, y1 = .5, x2 = .9, y2 = .5)
    } else colours[1L]
  }
  # Give the fill enough area at the standard native legend size, even for
  # translucent ribbons. A shallow turn leaves room for both curved edges.
  edges <- ggchord_ribbon_key_outline(c(.13, .64), c(.87, .36), .40, params$tip)
  xy <- rbind(edges$upper, edges$lower[rev(seq_len(nrow(edges$lower))), ])
  polygonGrob(unit(xy[, 1L], "npc"), unit(xy[, 2L], "npc"),
    gp = gpar(fill = fill, col = scales::alpha(data$colour %||% NA_character_, opacity),
      lwd = (data$linewidth %||% .25) * ggplot2::.pt, lty = data$linetype %||% 1,
      linejoin = "round"))
}

# Preserve complete fronts in exported data and add separate decoration at draw time.
GeomRibbonFlow <- ggproto("GeomRibbonFlow", ggplot2::GeomPolygon,
  default_aes = ggplot2::aes(fill = "grey70", colour = "#53776A", alpha = .6, linewidth = .18,
    linetype = 1, fill_from = NA_character_, fill_to = NA_character_,
    flow_qn = 0, flow_sn = 0),
  extra_params = c("na.rm", "flow", "tip", "tip_length", ".front_axis"),
  draw_panel = function(data, panel_params, coord, na.rm = FALSE, rule = "evenodd",
      flow = FALSE, tip = "none", tip_length = 2, .front_axis = NULL) {
    if (!flow && tip == "none")
      return(ggplot2::GeomPolygon$draw_panel(data, panel_params, coord, rule = rule))
    groups <- split(data, data$group)
    device_pixels <- if (dev.cur() == 1L) 1e6 else prod(dev.size("px"))
    pixel_budget <- min(8e6, max(2e6, device_pixels * 4)) / max(1, length(groups))
    pats <- tryCatch(grDevices::dev.capabilities("patterns")$patterns, error = function(e) FALSE)
    supports_linear_grad <- is.character(pats) && "LinearGradient" %in% pats
    # During gtable construction the active viewport is normally the full
    # canvas, not the eventual panel. Use the same metric as geometry export.
    context <- ggchord_render_context()
    index <- as.integer(data$PANEL[1L])
    if (length(context$facet_contexts) && length(index) && !is.na(index))
      context <- context$facet_contexts[[index]]
    metric <- context$panel_mm
    if (length(metric) != 2L || any(!is.finite(metric)) || any(metric <= 0))
      metric <- c(convertWidth(unit(1, "npc"), "mm", TRUE),
        convertHeight(unit(1, "npc"), "mm", TRUE))
    grobs <- lapply(groups, function(d) {
      trace <- ggchord_ribbon_trace(d, tip, tip_length, coord, panel_params, metric, .front_axis)
      if (is.null(trace))
        return(ggplot2::GeomPolygon$draw_panel(d, panel_params, coord, rule = rule))
      xy <- trace$polygon
      border <- d[rep(1L, nrow(xy)), , drop = FALSE]
      border$x <- xy[, 1L]; border$y <- xy[, 2L]
      if (!flow) return(ggplot2::GeomPolygon$draw_panel(border, panel_params, coord, rule = rule))
      endpoints <- c(d$fill_from[1L], d$fill_to[1L])
      if (anyNA(endpoints)) return(nullGrob())
      opacity <- col2rgb(endpoints, alpha = TRUE)[4L, ] / 255
      if (supports_linear_grad && ggchord_opt("opt_native_gradient", TRUE) && is.null(trace$paint$t)) {
        # Use native grid::linearGradient() when the device supports it and the
        # ribbon is untwisted with gently curved centerline and fronts nearly
        # perpendicular to the chord vector; convert p0/p1 to grob-bbox NPC!
        center <- (trace$edge1 + trace$edge2) / 2
        c_tr <- coord$transform(data.frame(x = center[, 1L], y = center[, 2L]), panel_params)
        p0 <- c(c_tr$x[1L], c_tr$y[1L])
        p1 <- c(c_tr$x[nrow(c_tr)], c_tr$y[nrow(c_tr)])
        dx <- p1[1L] - p0[1L]; dy <- p1[2L] - p0[2L]
        chord_len <- sqrt(dx * dx + dy * dy)
        if (is.finite(chord_len) && chord_len > 1e-6) {
          ux <- dx / chord_len; uy <- dy / chord_len
          vx <- c_tr$x - p0[1L]; vy <- c_tr$y - p0[2L]
          along <- vx * ux + vy * uy
          perp <- abs(-vx * uy + vy * ux)
          monotonic <- all(diff(along) >= -0.02 * chord_len)
          if (monotonic && max(perp) <= 0.12 * chord_len) {
            e1_tr <- coord$transform(data.frame(x = trace$edge1[, 1L], y = trace$edge1[, 2L]), panel_params)
            e2_tr <- coord$transform(data.frame(x = trace$edge2[, 1L], y = trace$edge2[, 2L]), panel_params)
            nq <- as.integer(d$flow_qn[1L]); ns <- as.integer(d$flow_sn[1L])
            poly_tr <- coord$transform(data.frame(x = xy[, 1L], y = xy[, 2L]), panel_params)
            # Reject ribbons whose side edges twist/cross or whose end fronts are oblique to the chord
            s_vec <- cbind(e2_tr$x - e1_tr$x, e2_tr$y - e1_tr$y)
            c_dir <- c(-uy, ux)
            proj_sides <- s_vec[, 1L] * c_dir[1L] + s_vec[, 2L] * c_dir[2L]
            untwisted <- all(proj_sides > 0) || all(proj_sides < 0)
            q_spread <- max(abs((c(e1_tr$x[1L], e2_tr$x[1L]) - p0[1L]) * ux +
                                (c(e1_tr$y[1L], e2_tr$y[1L]) - p0[2L]) * uy))
            s_spread <- max(abs((c(e1_tr$x[nrow(e1_tr)], e2_tr$x[nrow(e2_tr)]) - p1[1L]) * ux +
                                (c(e1_tr$y[nrow(e1_tr)], e2_tr$y[nrow(e2_tr)]) - p1[2L]) * uy))
            if (untwisted && q_spread <= 0.03 * chord_len && s_spread <= 0.03 * chord_len) {
              xr <- range(poly_tr$x, finite = TRUE)
              yr <- range(poly_tr$y, finite = TRUE)
              wx <- xr[2L] - xr[1L]; wy <- yr[2L] - yr[1L]
              g_x1 <- if (wx > 1e-12) (p0[1L] - xr[1L]) / wx else 0.5
              g_y1 <- if (wy > 1e-12) (p0[2L] - yr[1L]) / wy else 0.5
              g_x2 <- if (wx > 1e-12) (p1[1L] - xr[1L]) / wx else 0.5
              g_y2 <- if (wy > 1e-12) (p1[2L] - yr[1L]) / wy else 0.5
              n_stops <- 16L
              cols_g <- alpha(
                grDevices::colorRampPalette(endpoints, space = "Lab")(n_stops),
                (if (is.na(d$alpha[1L])) 1 else d$alpha[1L]) *
                  seq(opacity[1L], opacity[2L], length.out = n_stops)
              )
              grad <- grid::linearGradient(
                colours = cols_g,
                stops = seq(0, 1, length.out = n_stops),
                x1 = unit(g_x1, "npc"), y1 = unit(g_y1, "npc"),
                x2 = unit(g_x2, "npc"), y2 = unit(g_y2, "npc"),
                extend = "pad"
              )
              return(grid::pathGrob(
                x = unit(poly_tr$x, "npc"), y = unit(poly_tr$y, "npc"),
                rule = rule,
                gp = gpar(
                  fill = grad,
                  col = if (is.na(d$colour[1L])) NA else d$colour[1L],
                  lwd = (d$linewidth[1L] %||% 0.18) * ggplot2::.pt,
                  lty = d$linetype[1L] %||% 1,
                  linejoin = "round"
                )
              ))
            }
          }
        }
      }
      n <- max(2L, (trace$paint$count %||% nrow(trace$edge1)) - 1L)
      colors <- alpha(grDevices::colorRampPalette(endpoints, space = "Lab")(n),
        seq(opacity[1L], opacity[2L], length.out = n))
      fill <- ggchord_ribbon_mesh_fill(trace$edge1, trace$edge2, xy, colors, d$alpha[1L],
        coord, panel_params, pixel_budget, progress = trace$paint$t)
      border$fill <- NA
      grobTree(fill,
        ggplot2::GeomPolygon$draw_panel(border, panel_params, coord, rule = rule))
    })
    do.call(grobTree, grobs)
  },
  draw_key = ggchord_ribbon_key)

ggchord_ribbon_flow <- function(layer, geometry, layout, plot) {
  if (!identical(layer$ggchord_type, "ribbon") || !nrow(geometry))
    return(list(layer = layer, data = geometry))
  flow <- identical(layer$ggchord_params$fill_mode, "endpoint")
  mapping <- layer$ggchord_input_mapping
  channels <- c(names(mapping), names(layer$aes_params))
  if (!flow && any(c("fill_from", "fill_to") %in% channels))
    ggchord_stop("Endpoint colours require fill_mode = 'endpoint'")
  if (flow) {
    if ("fill" %in% channels) ggchord_stop("Endpoint ribbons use fill_from and fill_to")
    scopes <- ggchord_scale_scopes(plot)
    for (channel in c("fill_from", "fill_to")) {
      if (channel %in% names(layer$aes_params)) next
      scoped <- any(vapply(scopes, function(scope) {
        channel %in% scope$aesthetics && any(vapply(plot$layers[scope$selected],
          function(candidate) identical(candidate$ggchord_layer_id, layer$ggchord_layer_id), logical(1)))
      }, logical(1)))
      if (!channel %in% names(mapping) || (!plot$scales$has_scale(channel) && !scoped))
        ggchord_stop("Endpoint ribbons require a fixed colour or an explicit scale for ", channel)
    }
  }
  layer$mapping$flow_qn <- aes(flow_qn = I(.q_n))$flow_qn
  layer$mapping$flow_sn <- aes(flow_sn = I(.s_n))$flow_sn
  coord <- plot$coordinates
  if (isTRUE(coord$ggchord_collinear) && !isTRUE(coord$ggchord_sankey) &&
      !isTRUE(coord$ggchord_radial) && identical(layer$ggchord_params$link_avoid, "smooth") &&
      identical(layer$ggchord_params$link_branch, "none") &&
      !identical(layer$ggchord_params$tip, "none")) {
    frames <- layout$panel_references %||% list(layout)
    straight <- vapply(frames, function(frame)
      !isTRUE(frame$curved_backbone) && !anyDuplicated(frame$sequence_reference$y), logical(1))
    if (all(straight)) layer$geom_params$.front_axis <-
      if (identical(coord$collinear_seq_axis, "vertical")) 1L else 2L
  }
  if (ggchord_collinear_row_styles(coord) || isTRUE(coord$ggchord_radial)) {
    inherited <- if (isTRUE(layer$inherit.aes)) names(plot$mapping)
    explicit <- c(names(mapping), names(layer$aes_params), inherited)
    # AsIs line types draw directly and leave other layers' scales untouched.
    if (!any(c("linetype", "ribbon_linetype") %in% explicit))
      layer$mapping$linetype <- aes(linetype = I(linetype_val))$linetype
  }
  list(layer = layer, data = geometry)
}

# Paint the mesh once so translucent strips cannot accumulate edge seams.
# Geometry/outlines remain the original paths; only the continuous fill is raster.
ggchord_ribbon_mesh_fill <- function(edge1,edge2,outline,colours,alpha,coord,panel_params,
    pixel_budget=8e6,progress=NULL) {
  transform <- function(xy) {
    d <- coord$transform(data.frame(x=xy[,1],y=xy[,2]),panel_params)
    cbind(x=d$x,y=d$y)
  }
  a<-transform(edge1);b<-transform(edge2);polygon<-transform(outline)
  limits<-c(range(polygon[,1]),range(polygon[,2]))
  canvas<-dev.size('in');pixels<-dev.size('px')
  resolution<-pmax(150,pixels/canvas)
  panel_inches<-c(convertWidth(unit(1,'npc'),'in',TRUE),
    convertHeight(unit(1,'npc'),'in',TRUE))
  dimensions<-pmax(2L,pmin(1600L,ceiling(c(diff(limits[1:2]),diff(limits[3:4]))*panel_inches*resolution)))
  reduced <- prod(dimensions)>pixel_budget
  if(reduced)dimensions <- pmax(2L,floor(dimensions*sqrt(pixel_budget/prod(dimensions))))
  nx<-dimensions[1];ny<-dimensions[2]
  xx<-seq(limits[1],limits[2],length.out=nx+1L);xx<-(head(xx,-1)+tail(xx,-1))/2
  yy<-seq(limits[3],limits[4],length.out=ny+1L);yy<-(head(yy,-1)+tail(yy,-1))/2
  # Outside the two sampled side edges only the true curved endpoint cap can
  # remain. Its colour is the corresponding endpoint, not screen-x colour.
  q<-colMeans(rbind(a[1,],b[1,]));s<-colMeans(rbind(tail(a,1),tail(b,1)))
  t<-progress %||% seq(0,1,length.out=nrow(a))
  idx_mat <- .Call(
    c_ribbon_mesh_rasterize,
    as.double(a[, 1L]), as.double(a[, 2L]),
    as.double(b[, 1L]), as.double(b[, 2L]),
    as.double(t),
    as.double(polygon[, 1L]), as.double(polygon[, 2L]),
    as.double(xx), as.double(yy),
    as.double(q[1L]), as.double(q[2L]),
    as.double(s[1L]), as.double(s[2L])
  )
  ramp<-if(all(is.na(colours)))rep(NA_character_,256) else
    grDevices::colorRampPalette(colours,space='Lab')(256)
  opacity<-if(all(is.na(colours))) rep(0,256) else approx(seq(0,1,length.out=length(colours)),
    col2rgb(colours,alpha=TRUE)[4,]/255,xout=seq(0,1,length.out=256))$y
  # Resolve the finite colour palette once, then look up each pixel (0 -> NA).
  palette <- c(NA_character_, scales::alpha(ramp, (if (is.na(alpha)) 1 else alpha) * opacity))
  raster <- matrix(palette[idx_mat + 1L], ny, nx)
  grob <- grid::rasterGrob(as.raster(raster),
    x=mean(limits[1:2]),y=mean(limits[3:4]),width=diff(limits[1:2]),height=diff(limits[3:4]),
    default.units='npc',interpolate=TRUE)
  device_dimensions <- pmax(2L,ceiling(c(diff(limits[1:2]),diff(limits[3:4]))*panel_inches*(pixels/canvas)))
  attr(grob,"ggchord_reduced_fill") <- any(dimensions < .8*device_dimensions)
  grob
}
