# Resolve order once for the plot. Facet panels use the same relative order
# even when they display different subsets of the registered layers.
ggchord_prepare_track_layout <- function(plot) {
  entries <- plot$ggchord$track_entries
  known <- names(Filter(function(entry) !is.null(entry$layout), entries))
  tracks <- Filter(function(entry) length(entry$members) > 0L, entries)
  unknown <- setdiff(names(tracks), known)
  if (length(unknown)) {
    id <- unknown[1L]
    closest <- if (length(known)) known[which.min(as.vector(utils::adist(id, known)))]
    ggchord_stop("Unknown track '", id, "'. ",
      if (length(closest)) paste0("Did you mean '", closest, "'? Available tracks: ",
        paste(known, collapse = ", "), ". "),
      "Declare it with layout_track(id = '", id, "').")
  }
  created <- vapply(tracks, `[[`, integer(1), "created_index")
  tracks <- tracks[order(created)]
  grid <- isTRUE(plot$coordinates$ggchord_grid)
  matrix_coord <- isTRUE(plot$coordinates$ggchord_matrix)
  bands <- lapply(tracks, function(entry) {
    band <- entry$layout
    band$axis_position <- band[["axis_position"]] %||% "start"
    reg_val <- band[["region"]]
    ax_val <- band[["axis"]]
    if (grid) {
      if (!is.null(reg_val) || !is.null(ax_val))
        ggchord_stop("layout_track(): region and axis require coord_matrix()")
      band$side <- band[["side"]] %||% plot$ggchord$grid_track_side[[entry$members[1L]]] %||% "top"
      if (!band$side %in% c("top", "bottom", "left", "right"))
        ggchord_stop("layout_track(): choose top, bottom, left or right for a grid")
      if (is.null(band[["rows"]]) && !is.null(band[["axis_sequences"]]))
        ggchord_stop("layout_track(): a global grid track has no per-sequence axes")
      band$space_mode <- if (is.null(band[["rows"]])) "external" else "internal"
      band$axis_show <- band[["axis_show"]] %||% TRUE
    } else if (matrix_coord) {
      if (!is.null(band[["rows"]]) || !is.null(band[["rings"]]))
        ggchord_stop("layout_track(): rows require coord_grid() and rings require coord_circular()")
      if (identical(reg_val, "diag")) {
        band$side <- "diag"
        band$host_axis <- "x"
        band$space_mode <- "region_reuse"
        band$axis_show <- band[["axis_show"]] %||% FALSE
      } else {
        side <- band[["side"]]
        if (is.null(side))
          ggchord_stop("layout_track(): in coord_matrix(), specify side = 'top'/'bottom'/'left'/'right' for marginal tracks or region = 'diag' for diagonal cell tracks")
        if (side %in% c("inside", "outside"))
          ggchord_stop("layout_track(): side = '", side, "' requires coord_circular()")
        if (side %in% c("positive", "negative")) {
          if (is.null(ax_val))
            ggchord_stop("layout_track(): side = '", side, "' is ambiguous in coord_matrix(); specify axis = 'x'/'y' or use side = 'top'/'bottom'/'left'/'right'")
          side <- if (ax_val == "x") {
            if (side == "positive") "top" else "bottom"
          } else {
            if (side == "positive") "right" else "left"
          }
        } else if (!is.null(ax_val)) {
          expected_axis <- if (side %in% c("top", "bottom")) "x" else "y"
          if (!identical(ax_val, expected_axis))
            ggchord_stop("layout_track(): side = '", side, "' anchors axis = '", expected_axis, "', not '", ax_val, "'")
        }
        band$side <- side
        band$host_axis <- if (side %in% c("top", "bottom")) "x" else "y"
        band$space_mode <- "external"
        band$axis_show <- band[["axis_show"]] %||% TRUE
      }
    } else {
      if (!is.null(reg_val) || !is.null(ax_val))
        ggchord_stop("layout_track(): region and axis require coord_matrix()")
      side <- band[["side"]] %||% "positive"
      if (isTRUE(plot$coordinates$ggchord_circular) && side %in% c("inside", "outside"))
        side <- if (side == "inside") "negative" else "positive"
      if (!side %in% c("positive", "negative") || !is.null(band[["rows"]]))
        ggchord_stop("layout_track(): rows and grid sides require coord_grid()")
      band$side <- if (side == "positive") "outside" else "inside"
      band$space_mode <- "external"
      band$axis_show <- band[["axis_show"]] %||% TRUE
    }
    band$width <- band[["width"]] %||% 4
    band$gap <- band[["gap"]] %||% 1
    band
  })
  for (side in unique(vapply(bands, `[[`, character(1), "side"))) {
    ids <- names(Filter(function(band) band$side == side, bands))
    orders <- lapply(bands[ids], `[[`, "track_order")
    used <- unlist(orders, use.names = FALSE)
    if (anyDuplicated(used))
      ggchord_stop("layout_track(): repeated explicit order ", used[anyDuplicated(used)],
        " on the ", switch(side, outside = "positive", inside = "negative", side), " side")
    next_order <- 1L
    for (id in ids[lengths(orders) == 0L]) {
      while (next_order %in% used) next_order <- next_order + 1L
      bands[[id]]$track_order <- next_order
      next_order <- next_order + 1L
    }
  }
  plot$ggchord$track_bands <- bands
  plot
}

ggchord_track_band_dimensions <- function(band, seqs, plot) {
  resolve <- function(value, field, default) {
    mm <- ggchord_geometry_parameter(value, seqs, plot$ggchord, field, default)
    list(native = setNames(rep(0, length(seqs)), seqs), mm = mm)
  }
  list(width = resolve(band$width, "thickness", 4), gap = resolve(band$gap, "gap", 1))
}

ggchord_track_frame <- function(pos, id, layout) {
  ref <- layout$sequence_reference
  if (isTRUE(layout$collinear)) return(list(base = cbind(
    ggchord_collinear_x(pos, id, ref), rep(unname(ref$y[id]), length(pos))),
    normal = cbind(rep(0, length(pos)), rep(1, length(pos))), mapper_sign = 1))
  fraction <- pos / unname(ref$lens[id])
  if (ref$orientation[id] != 1) fraction <- 1 - fraction
  angles <- unname(ref$starts[id]) + fraction * unname(ref$ends[id] - ref$starts[id])
  reference <- ref$refs[[id]]
  if (isTRUE(reference$circle)) {
    r <- unname(ref$radius[id])
    base <- cbind(r * cos(angles), r * sin(angles))
    normal <- cbind(cos(angles), sin(angles))
    rot <- layout$rotation %||% 0
    return(list(base = ggchord_rotate_points(base, rot),
      normal = ggchord_rotate_points(normal, rot), mapper_sign = 1))
  }
  cache <- layout$track_frame_cache
  info <- if (!is.null(cache)) cache[[id]] else NULL
  if (is.null(info)) {
    # Continuous interpolation avoids quantizing short quantitative intervals
    # to the nearest precomputed backbone sample.
    path <- reference$path
    before <- pmax(1L, seq_len(nrow(path)) - 1L)
    after <- pmin(nrow(path), seq_len(nrow(path)) + 1L)
    # A geometrically closed backbone has one tangent at its duplicated seam.
    # One-sided endpoint differences cross even a narrow inward offset there.
    # This is geometric closure, not an inference of biological circularity.
    if (nrow(path) > 2L &&
        sqrt((path$x[1L] - tail(path$x, 1L))^2 +
             (path$y[1L] - tail(path$y, 1L))^2) <=
          1e-10 * max(1, diff(range(path$x)), diff(range(path$y)))) {
      before[1L] <- nrow(path) - 1L
      after[nrow(path)] <- 2L
    }
    dx <- path$x[after] - path$x[before]; dy <- path$y[after] - path$y[before]
    norm <- sqrt(dx^2 + dy^2)
    if (any(norm <= 0)) ggchord_stop("Track backbone has an undefined local normal")
    nx <- -dy / norm; ny <- dx / norm
    sample <- map_to_curve_many(reference$angles, unname(ref$radius[id]), reference)
    outward <- map_to_curve_many(reference$angles, unname(ref$radius[id]) + 1, reference) - sample
    sign <- if (median(rowSums(sample * outward)) < 0) -1 else 1
    info <- list(
      angles = reference$angles, px = path$x, py = path$y,
      nx = nx, ny = ny, dr = unname(ref$radius[id]) - reference$r0,
      sign = sign
    )
    if (!is.null(cache)) cache[[id]] <- info
  }
  nx_i <- approx(info$angles, info$nx, xout = angles, rule = 2)$y
  ny_i <- approx(info$angles, info$ny, xout = angles, rule = 2)$y
  n_len <- sqrt(nx_i^2 + ny_i^2)
  nx_i <- nx_i / n_len; ny_i <- ny_i / n_len
  px_i <- approx(info$angles, info$px, xout = angles, rule = 2)$y
  py_i <- approx(info$angles, info$py, xout = angles, rule = 2)$y
  base <- cbind(px_i + nx_i * info$dr, py_i + ny_i * info$dr)
  normal <- cbind(nx_i * info$sign, ny_i * info$sign)
  rot <- layout$rotation %||% 0
  list(base = ggchord_rotate_points(base, rot),
    normal = ggchord_rotate_points(normal, rot), mapper_sign = info$sign)
}

ggchord_track_units <- function(normal, layout) {
  context <- ggchord_render_context()
  units <- context$units_per_mm
  if (length(units) != 2L || any(!is.finite(units)) || any(units <= 0))
    units <- rep((layout$text_units_per_inch %||% .35) / 25.4, 2L)
  1 / sqrt((normal[, 1L] / units[1L])^2 + (normal[, 2L] / units[2L])^2)
}

ggchord_track_metric_vector <- function(vector, id, layout) {
  if (isTRUE(layout$collinear) && isTRUE((layout$track_projection_axis %||% layout$seq_axis) %in% c("vertical", "sankey")))
    return(cbind(-vector[, 2], vector[, 1]))
  theta <- layout$radial_angles[id]
  if (is.null(theta)) return(vector)
  cbind(vector[,1] * cos(theta) - vector[,2] * sin(theta),
    vector[,1] * sin(theta) + vector[,2] * cos(theta))
}

ggchord_track_point <- function(pos, id, offset_native, offset_mm, layout) {
  frame <- ggchord_track_frame(pos, id, layout)
  offset <- offset_native + offset_mm * ggchord_track_units(ggchord_track_metric_vector(frame$normal, id, layout), layout)
  frame$base + frame$normal * offset
}

ggchord_empty_track_geometry <- function() data.frame(x = numeric(), y = numeric(),
  group = integer(), source_row = integer(), seq_id = character(), track_id = character(),
  label = character(), .component = character(), stringsAsFactors = FALSE)

ggchord_track_polygons_overlap <- function(a, b) {
  a <- a[c("x", "y")]
  b <- b[c("x", "y")]
  if (max(a$x) <= min(b$x) || max(b$x) <= min(a$x) ||
      max(a$y) <= min(b$y) || max(b$y) <= min(a$y)) return(FALSE)
  if (ggchord_point_in_polygon(a$x[1L], a$y[1L], b) ||
      ggchord_point_in_polygon(b$x[1L], b$y[1L], a)) return(TRUE)
  aa <- rbind(as.matrix(a), as.matrix(a[1L, ])); bb <- rbind(as.matrix(b), as.matrix(b[1L, ]))
  lower <- pmin(bb[-1L, , drop = FALSE], bb[-nrow(bb), , drop = FALSE])
  upper <- pmax(bb[-1L, , drop = FALSE], bb[-nrow(bb), , drop = FALSE])
  for (i in seq_len(nrow(a))) {
    candidates <- which(upper[, 1L] >= min(aa[i:(i + 1L), 1L]) &
      lower[, 1L] <= max(aa[i:(i + 1L), 1L]) &
      upper[, 2L] >= min(aa[i:(i + 1L), 2L]) &
      lower[, 2L] <= max(aa[i:(i + 1L), 2L]))
    for (j in candidates) if (ggchord_segment_intersects(aa[i, ], aa[i + 1L, ], bb[j, ], bb[j + 1L, ])) return(TRUE)
  }
  FALSE
}

ggchord_track_domain_values <- function(data, params) {
  vals <- c(data$track_value, data$track_ymin, data$track_ymax, data$yend)
  if (!any(is.finite(vals))) return(numeric())
  c(vals, if (params$track_kind == "bar") params$baseline)
}

ggchord_train_track_scale <- function(plot, id, values) {
  sc <- ggchord_track_y_scale(plot, id) %||% scale_y_continuous()
  sc <- sc$clone()
  if (is.null(sc$ggchord_track_axis)) sc$ggchord_track_axis <- TRUE
  quantity <- plot$ggchord$track_quantities[[id]]
  if (length(quantity$unit)) sc$ggchord_track_unit <- quantity$unit
  if (length(quantity$label) && is_waiver(sc$name)) sc$name <- quantity$label
  finite <- values[!is.na(values)]
  transformed <- suppressWarnings(sc$transform(finite))
  if (any(!is.finite(transformed))) ggchord_stop("Track '", id, "' has values/baseline incompatible with its scale transform")
  sc$train(transformed)
  has_domain <- length(finite) > 0L || (is.numeric(sc$limits) && all(is.finite(sc$limits)))
  if (has_domain) {
    limits <- sc$get_limits()
    if (length(limits) != 2L || any(!is.finite(limits)) || is.unsorted(limits))
      ggchord_stop("Track numerical scale limits must define an ordered finite domain")
    expand <- sc$expand
    if (is_waiver(expand)) expand <- ggplot2::expansion(mult = .05)
    sc$ggchord_track_range <- scales::expand_range(limits,
      mul = expand[c(1L, 3L)], add = expand[c(2L, 4L)])
  }
  list(scale = sc, has_domain = has_domain)
}

ggchord_track_fraction <- function(scale, values) {
  if (!length(values)) return(numeric())
  if (is.null(scale$ggchord_track_range)) return(rep(NA_real_, length(values)))
  scale$rescale(scale$map(values), range = scale$ggchord_track_range)
}

ggchord_train_track_domains <- function(plot, values) {
  domains <- list()
  for (id in names(values)) {
    if (!is.null(domains[[id]])) next
    group <- ggchord_track_y_scale(plot, id)$ggchord_track_group %||% id
    members <- intersect(group, names(values))
    trained <- ggchord_train_track_scale(plot, id, unlist(values[members], use.names = FALSE))
    domains[members] <- rep(list(trained), length(members))
  }
  domains
}

ggchord_facet_track_scales <- function(plot, sources, members, panels) {
  values <- list()
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    p <- layer$ggchord_params
    if (!identical(layer$ggchord_type, "track") || p$track_kind == "tile" ||
        (is.numeric(layer$layout) && !any(panels$PANEL %in% layer$layout))) next
    scale <- ggchord_track_y_scale(plot, p$track_id)
    if (isTRUE(scale$ggchord_facet_domain %in% c("panel", "ring")) ||
        inherits(scale$ggchord_facet_domain, "ggchord_scale_by")) next
    rows <- unique(members[[i]]$.ggchord_input_index)
    values[[p$track_id]] <- c(values[[p$track_id]],
      ggchord_track_domain_values(sources[[i]][rows, , drop = FALSE], p))
  }
  ggchord_train_track_domains(plot, values)
}

ggchord_layout_tracks <- function(plot, layout, registry, inputs) {
  layout$track_projection_axis <- if (identical(ggchord_path_normal_axis(plot$coordinates), "x"))
    "vertical" else "horizontal"
  layout$track_frame_cache <- new.env(parent = emptyenv())
  layers <- Filter(function(l) identical(l$ggchord_type, "track"), plot$layers)
  seqs <- layout$seqs; ref <- layout$sequence_reference
  data <- lapply(layers, function(l) ggchord_resolve_layer_input(l, plot$ggchord$data$seq_data))
  for (i in seq_along(data)) {
    d <- data[[i]]; p <- layers[[i]]$ggchord_params
    if (is.null(d)) ggchord_stop("Track layers require explicit data")
    cols <- if (!is.null(p$native_geom) || p$track_kind == "line") "pos" else c("start", "end")
    ggchord_require_columns(d, c("seq_id", cols), "track layer")
    d$seq_id <- ggchord_conversion_ids(d$seq_id, "track layer")
    if (any(!d$seq_id %in% seqs)) ggchord_stop("Track input contains an unknown displayed accession; focus to window IDs explicitly")
    for (name in cols) if (!is.numeric(d[[name]]) || any(!is.finite(d[[name]])) ||
        (is.null(p$native_geom) && any(ggchord_cell_width(d$seq_id, ref) == 1 &
          d[[name]] != floor(d[[name]]))))
      ggchord_stop("Track coordinates must be finite and exact integers on cell domains")
    if (p$track_kind != "tile") {
      ggchord_require_columns(d, "track_value", "quantitative track")
      if (!is.numeric(d$track_value) || any(is.infinite(d$track_value))) ggchord_stop("Track values must be numeric; NA is allowed but Inf is not")
    } else if (is.null(p$native_geom) && "track_value" %in% names(d))
      ggchord_stop("Tile tracks use track_fill, not numerical height track_value")
    if (!"group" %in% names(d)) d$group <- rep(1L, nrow(d))
    if (anyNA(d$group)) ggchord_stop("Track series group IDs must be non-missing")
    if (isTRUE(p$closed)) {
      shown <- unique(d$seq_id)
      reference <- plot$ggchord$data$seq_data
      reference <- reference[match(shown, reference$seq_id), , drop = FALSE]
      source <- ggchord_focus_source(reference)
      gap <- plot$ggchord$sequence_layout$gap[shown]
      if (!isTRUE(layout$circular) || any(gap != 0) ||
          anyNA(source$length) || any(source$origin != 1 | reference$length != source$length) ||
          any(reference$topology %in% "linear"))
        ggchord_stop("closed=TRUE requires a complete circular reference without an angular gap")
    }
    if (p$track_kind == "line" && is.null(p$native_geom)) {
      groups <- split(seq_len(nrow(d)), interaction(match(d$seq_id, unique(d$seq_id)),
        match(d$group, unique(d$group)), drop = TRUE))
      for (g in groups) if (length(g) > 1L && any(diff(d$pos[g]) <= 0))
        ggchord_stop("Line positions must increase strictly within each accession/series; sort or resolve duplicates explicitly")
    }
    data[[i]] <- d
  }
  ids <- vapply(layers, function(l) l$ggchord_params$track_id, character(1))
  unique_ids <- unique(ids)
  rings <- ggchord_track_rings(plot, seqs)
  for (id in unique_ids) {
    entry <- plot$ggchord$track_entries[[id]]
    selected <- union(names(entry$ring_layouts), entry$selected_rings)
    if (length(selected) && (!isTRUE(layout$circular) || any(!selected %in% rings)))
      ggchord_stop("Unknown or non-circular ring in track ", id)
  }
  for (i in seq_along(data)) {
    selected <- plot$ggchord$track_entries[[ids[i]]]$selected_rings
    if (length(selected)) data[[i]] <- data[[i]][rings[data[[i]]$seq_id] %in% selected, , drop = FALSE]
  }
  ring_domains <- ggchord_ring_domains(plot, layers, data, rings)
  grouped_domains <- ggchord_grouped_track_domains(plot, layers, data, rings = rings)
  numeric_layers <- which(vapply(layers, function(l) l$ggchord_params$track_kind != "tile", logical(1)))
  values <- lapply(split(numeric_layers, ids[numeric_layers]), function(rows)
    unlist(lapply(rows, function(i) ggchord_track_domain_values(data[[i]],
      layers[[i]]$ggchord_params)), use.names = FALSE))
  shared <- plot$ggchord$shared_track_scales
  local <- ggchord_train_track_domains(plot, values[setdiff(names(values), names(shared))])
  declarations <- list(); scales <- list(); trained <- list()
  for (id in unique_ids) {
    members <- which(ids == id)
    pos <- plot$ggchord$track_bands[[id]]
    dimensions <- ggchord_track_band_dimensions(pos, seqs, plot)
    declarations[[id]] <- c(list(position = pos,
      layers = vapply(layers[members], function(l) l$ggchord_layer_id, character(1))), dimensions)
    numeric <- members[vapply(members, function(i) layers[[i]]$ggchord_params$track_kind != "tile", logical(1))]
    if (!length(numeric)) next
    declarations[[id]]$measure <- plot$ggchord$track_quantities[[id]]$measure
    training <- shared[[id]] %||% local[[id]]
    sc <- training$scale
    for (i in numeric) {
      position <- layers[[i]]$ggchord_params$native_position
      if ((identical(position, "stack") || inherits(position, "PositionStack")) &&
          !sc$get_transformation()$name %in% c("identity", "reverse"))
        ggchord_stop("Track '", id, "' cannot stack values on a nonlinear scale")
    }
    for (i in numeric) {
      p <- layers[[i]]$ggchord_params
      if (!training$has_domain || !any(is.finite(data[[i]]$track_value)) ||
          !p$native_geom %in% c("area", "bar", "col")) next
      baseline <- ggchord_track_fraction(sc, sc$transform(p$baseline))
      if (!is.finite(baseline) || baseline < 0 || baseline > 1)
        ggchord_stop("Track '", id, "' scale excludes its baseline; change limits or explicitly choose an oob policy")
    }
    scales[[id]] <- sc; trained[[id]] <- training$has_domain
  }
  # The first band starts from the reference centreline; each subsequent
  # band starts from the preceding band edge on the same physical side.
  bands <- list(); band_polygons <- list(); counters <- list()
  ordered <- order(vapply(declarations, function(x) x$position$track_order, numeric(1)), names(declarations))
  for (id in names(declarations)[ordered]) {
    declaration <- declarations[[id]]; p <- declaration$position
    direction <- if (p$side == "outside") 1 else -1
    entry <- plot$ggchord$track_entries[[id]]
    present <- unique(unlist(lapply(data[ids == id], function(d) as.character(d$seq_id))))
    for (seq in intersect(seqs, present)) {
      ring <- rings[[seq]]
      if (length(entry$selected_rings) && !ring %in% entry$selected_rings) next
      domain <- ring_domains[[id]][[ring]]
      if (!is.null(ring_domains[[id]]) && is.null(domain)) next
      declaration <- declarations[[id]]
      p <- declaration$position
      patch <- entry$ring_layouts[[ring]]
      if (length(patch)) {
        p[names(patch)] <- patch
        if (p$side %in% c("positive", "negative")) p$side <- if (p$side == "positive") "outside" else "inside"
        dimensions <- ggchord_track_band_dimensions(p, seqs, plot)
        declaration[names(dimensions)] <- dimensions
      }
      direction <- if (p$side == "outside") 1 else -1
      counter <- paste(seq, p$side, sep = "\r")
      start <- counters[[counter]] %||% list(native = 0, mm = 0)
      near_native <- start$native + unname(declaration$gap$native[seq])
      near_mm <- start$mm + unname(declaration$gap$mm[seq])
      width_native <- unname(declaration$width$native[seq]); width_mm <- unname(declaration$width$mm[seq])
      sample <- seq(0, ref$lens[[seq]], length.out = 65L)
      frame <- ggchord_track_frame(sample, seq, layout)
      lower <- ggchord_track_point(sample, seq, direction * near_native, direction * near_mm, layout)
      upper <- ggchord_track_point(sample, seq, direction * (near_native + width_native), direction * (near_mm + width_mm), layout)
      if (!isTRUE(layout$collinear) &&
          (ggchord_front_invalid(lower, frame$base) || ggchord_front_invalid(upper, frame$base)))
        ggchord_stop("Track '", id, "' band folds or self-intersects; reduce its width/gap or change sequence curvature/radius")
      offsets <- c(rowSums((lower - frame$base) * frame$normal), rowSums((upper - frame$base) * frame$normal))
      if (isTRUE(layout$circular) && any(rowSums(upper * frame$base) <= 0))
        ggchord_stop("Track inner band reaches the circular centre; reduce width or move tracks outside")
      row <- data.frame(track_id = id, seq_id = seq, side = p$side,
        order = p$track_order, direction = direction,
        offset_native = direction * near_native, offset_mm = direction * near_mm,
        width_native = width_native, width_mm = width_mm,
        normal_min = min(offsets), normal_max = max(offsets), mapper_sign = frame$mapper_sign,
        measurement_status = (ggchord_render_context()$status %||% "estimated"),
        domain_status = if (is.null(scales[[id]])) "categorical_or_fixed" else if (isTRUE(trained[[id]])) "trained" else "untrained",
        measure = declaration$measure %||% NA_character_,
        unit = scales[[id]]$ggchord_track_unit %||% NA_character_, stringsAsFactors = FALSE)
      if (isTRUE(layout$circular)) row$ring_id <- ring
      row$source_layers <- I(list(declaration$layers))
      row$limits <- I(list(if (isTRUE(trained[[id]])) scales[[id]]$get_transformation()$inverse(scales[[id]]$get_limits()) else numeric()))
      if (!is.null(domain)) {
        row$domain_status <- if (domain$has_domain) "trained" else "untrained"
        row$limits <- I(list(if (domain$has_domain)
          domain$scale$get_transformation()$inverse(domain$scale$get_limits()) else numeric()))
      }
      bands[[length(bands) + 1L]] <- row
      polygon <- rbind(lower, upper[nrow(upper):1L, , drop = FALSE])
      band_polygons[[length(band_polygons) + 1L]] <- data.frame(
        x = polygon[, 1], y = polygon[, 2], seq_id = seq, track_id = id)
      counters[[counter]] <- list(native = near_native + width_native, mm = near_mm + width_mm)
    }
  }
  band_table <- ggchord_rbind_fill(bands) %||% data.frame()
  if (!isTRUE(layout$collinear) && length(seqs) > 1L && NROW(band_table)) {
    paths <- setNames(lapply(seqs, function(other)
      ggchord_track_frame(seq(0, ref$lens[[other]], length.out = 65L), other, layout)$base), seqs)
    boxes <- ggchord_polygon_bounds(band_polygons)
    index <- ggchord_bounds_index(boxes$xmin, boxes$xmax, boxes$ymin, boxes$ymax)
    for (i in seq_len(nrow(band_table))) for (other in setdiff(seqs, band_table$seq_id[i])) {
      path <- paths[[other]]
      polygon <- band_polygons[[i]]
      margin <- 16 * .Machine$double.eps * max(1, abs(path), abs(unlist(boxes[i, ])))
      near <- which(path[, 1L] >= boxes$xmin[i] - margin & path[, 1L] <= boxes$xmax[i] + margin &
        path[, 2L] >= boxes$ymin[i] - margin & path[, 2L] <= boxes$ymax[i] + margin)
      if (any(vapply(near, function(j)
          ggchord_point_in_polygon(path[j, 1], path[j, 2], polygon), logical(1))))
        ggchord_stop("Track band reaches another sequence backbone; change sequence layout or reduce track width/gap")
    }
    for (i in seq_len(nrow(band_table) - 1L)) {
      near <- if (is.null(index)) seq.int(i + 1L, nrow(band_table)) else
        sort(ggchord_bounds_neighbours(index, c(boxes$xmin[i], boxes$xmax[i]), c(boxes$ymin[i], boxes$ymax[i])))
      near <- near[near > i & band_table$seq_id[near] != band_table$seq_id[i] &
        boxes$xmin[near] < boxes$xmax[i] & boxes$xmax[near] > boxes$xmin[i] &
        boxes$ymin[near] < boxes$ymax[i] & boxes$ymax[near] > boxes$ymin[i]]
      for (j in near) if (ggchord_track_polygons_overlap(band_polygons[[i]], band_polygons[[j]]))
          ggchord_stop("Tracks from different sequences intersect; change curvature/layout or reduce track widths")
    }
  }
  if (isTRUE(layout$collinear) && nrow(band_table)) {
    # A band may not spill over another backbone or another row's full band.
    bounds <- layout$sequence_layout
    positions <- match(band_table$seq_id, bounds$seq_id)
    lower <- bounds$y[positions] + band_table$normal_min
    upper <- bounds$y[positions] + band_table$normal_max
    for (i in seq_len(nrow(band_table))) {
      at <- positions[i]
      lo <- lower[i]; hi <- upper[i]
      others <- which(bounds$y != bounds$y[at] & bounds$xmax >= bounds$xmin[at] & bounds$xmin <= bounds$xmax[at])
      if (any(bounds$y[others] >= lo & bounds$y[others] <= hi))
        ggchord_stop("Track band reaches another backbone; increase layout_sequences(gap) or reduce track widths")
    }
    for (i in seq_len(nrow(band_table) - 1L)) {
      rows <- seq.int(i + 1L, nrow(band_table))
      ai <- positions[i]; bi <- positions[rows]
      near <- bounds$y[ai] != bounds$y[bi] & bounds$xmax[ai] >= bounds$xmin[bi] &
        bounds$xmax[bi] >= bounds$xmin[ai]
      if (any(near & pmin(upper[i], upper[rows]) > pmax(lower[i], lower[rows])))
        ggchord_stop("Tracks on different display rows overlap; increase layout_sequences(gap) or reduce track widths")
    }
  }
  diagnostics <- list()
  for (i in seq_along(layers)) {
    layer <- layers[[i]]; p <- layer$ggchord_params; d <- data[[i]]
    id <- unname(ids[i]); owner <- layer$ggchord_layer_id; geometry <- list(); group <- 0L
    sc <- scales[[id]]
    mapped <- if (p$track_kind == "tile") rep(1, nrow(d)) else if (isTRUE(trained[[id]]))
      ggchord_track_fraction(sc, suppressWarnings(sc$transform(d$track_value))) else rep(NA_real_, nrow(d))
    local_scales <- ring_domains[[id]]
    partition <- split(seq_len(nrow(d)), rings[d$seq_id])
    if (is.null(local_scales) && !is.null(grouped_domains[[id]])) {
      local_scales <- grouped_domains[[id]]$scales
      row_keys <- grouped_domains[[id]]$row_keys[[i]]
      partition <- split(seq_len(nrow(d)), row_keys)
    }
    if (!is.null(local_scales)) for (key in names(partition)) {
      rows <- partition[[key]]
      local_scale <- local_scales[[key]]$scale
      mapped[rows] <- ggchord_track_fraction(local_scale, local_scale$transform(d$track_value[rows]))
    }
    if (any(!is.na(mapped) & (!is.finite(mapped) | mapped < 0 | mapped > 1)))
      ggchord_stop("Track scale oob policy allows values outside its physical band; use limits with censor or squish")
    reason <- ifelse(is.na(mapped), ifelse(is.na(d$track_value %||% rep(NA_real_, nrow(d))), "missing_value", "outside_scale_limits"), "retained")
    clipped <- rep(FALSE, nrow(d))
    band_for <- function(seq) band_table[band_table$track_id == id & band_table$seq_id == seq, , drop = FALSE]
    at_value <- function(pos, seq, value) {
      b <- band_for(seq)
      ggchord_track_point(pos, seq,
        b$offset_native + b$direction * value * b$width_native,
        b$offset_mm + b$direction * value * b$width_mm, layout)
    }
    add <- function(xy, source, seq, component) {
      group <<- group + 1L
      geometry[[length(geometry) + 1L]] <<- data.frame(x = xy[, 1L], y = xy[, 2L],
        group = group, source_row = rep_len(source, nrow(xy)), seq_id = unname(seq),
        track_id = id, label = NA_character_, .component = component, stringsAsFactors = FALSE)
    }
    # Statistics and data positions remain in source units. Convert native
    # residue centres and native widths only when projecting their geometry.
    draw_data <- d
    is_pt <- ggchord_cell_width(d$seq_id, ref) == 0
    min_pos <- ifelse(is_pt, 0, 1)
    # Coverage centres are already physical edge coordinates. Other computed
    # positions can legitimately lie between source cells.
    if (identical(p$native_stat, "coverage")) min_pos[] <- 0
    if (!is.null(p$native_geom)) {
      if (p$native_geom %in% c("point", "line", "path", "step", "area", "ribbon", "linerange", "errorbar", "text")) {
        sequence_length <- unname(ref$lens[d$seq_id])
        lower <- min_pos; upper <- sequence_length
        if (!p$native_stat %in% c("coverage", "identity")) {
          shift <- ggchord_cell_edge(rep(0, nrow(d)), p$location_type %||% "center", continuous = is_pt)
          lower <- -shift
          upper <- sequence_length - shift
        }
        outside <- is.finite(mapped) & (d$pos < lower | d$pos > upper)
        if (any(outside)) {
          if (p$bounds == "error") ggchord_stop("Track sample coordinate outside sequence length")
          draw_data$pos[outside] <- pmax(lower[outside], pmin(d$pos[outside], upper[outside]))
        }
      }
      if (identical(p$native_geom, "rect")) {
        if (any(is.finite(d$start) & is.finite(d$end) & d$start > d$end))
          ggchord_stop("geom_track_rect(): start must not exceed end")
        loc <- p$location_type %||% c("start", "end")
        draw_data$start <- ggchord_cell_edge(d$start, loc[1L], continuous = is_pt)
        draw_data$end <- ggchord_cell_edge(d$end, loc[2L], continuous = is_pt)
        draw_data$pos <- (draw_data$start + draw_data$end) / 2
      } else if (identical(p$native_geom, "segment")) {
        if (isTRUE(p$segment_interval_x) && any(is.finite(d$pos) & is.finite(d$xend) & d$pos > d$xend))
          ggchord_stop("geom_track_segment(): start must not exceed end")
        loc <- p$location_type %||% if (isTRUE(p$segment_interval_x)) c("start", "end") else c("center", "center")
        draw_data$pos <- ggchord_cell_edge(d$pos, loc[1L], continuous = is_pt)
        if (!is.null(d$xend)) draw_data$xend <- ggchord_cell_edge(d$xend, loc[2L], continuous = is_pt)
        draw_data$start <- draw_data$pos
        draw_data$end <- draw_data$xend %||% draw_data$pos
      } else {
        if (!identical(p$native_stat, "coverage")) {
          draw_data$pos <- ggchord_cell_edge(draw_data$pos, p$location_type %||% "center", continuous = is_pt)
          if (!is.null(d$xend)) draw_data$xend <- ggchord_residue_center(d$xend, continuous = is_pt)
          draw_data$start <- ggchord_residue_center(d$start, continuous = is_pt)
          draw_data$end <- ggchord_residue_center(d$end, continuous = is_pt)
        }
      }
    }
    if (identical(p$native_geom, "point")) {
      heights <- mapped
      geometry <- list(ggchord_track_points(draw_data, p, layout, at_value, heights))
    } else if (!is.null(p$native_geom) && p$track_kind != "tile") {
      draw_rows <- seq_len(nrow(d))
      if (identical(p$native_geom, "segment") && p$bounds == "clip") {
        len <- unname(ref$lens[d$seq_id])
        lo <- pmin(draw_data$pos, draw_data$xend)
        hi <- pmax(draw_data$pos, draw_data$xend)
        outside <- hi < 0 | lo > len
        clipped <- (lo < 0 | hi > len) & !outside
        reason[outside] <- "outside_window"
        draw_rows <- which(!outside)
      }
      if (p$track_kind == "bar" && p$bounds == "clip") {
        # Native columns already carry edge coordinates: base 1 spans [0, 1].
        # Touching the frame at a single edge adds no visible interval width.
        sequence_length <- unname(ref$lens[d$seq_id])
        exceeds <- draw_data$start < 0 | draw_data$end > sequence_length
        outside <- exceeds & (draw_data$end <= 0 | draw_data$start >= sequence_length)
        clipped <- exceeds & !outside
        reason[outside] <- "outside_window"
        draw_rows <- which(!outside)
        draw_data$start <- pmax(0, draw_data$start)
        draw_data$end <- pmin(sequence_length, draw_data$end)
      }
      if (is.null(local_scales)) {
        geometry <- list(ggchord_track_native_geometry(draw_data, p, layout, sc, at_value, draw_rows))
      } else for (key in names(partition)) {
        rows <- partition[[key]]
        g <- ggchord_track_native_geometry(draw_data[rows, , drop = FALSE], p, layout,
          local_scales[[key]]$scale, at_value, which(rows %in% draw_rows))
        if (nrow(g)) {
          g$source_row <- rows[g$source_row]
          g$group <- paste(key, g$group, sep = "/")
          geometry[[length(geometry) + 1L]] <- g
        }
      }
    } else if (p$track_kind == "line") {
      usable <- !is.na(mapped)
      outside <- d$pos < min_pos | d$pos > unname(ref$lens[d$seq_id])
      if (any(outside) && p$bounds == "error") ggchord_stop("Track sample coordinate outside sequence length")
      usable[outside] <- FALSE; reason[outside] <- "outside_window"; clipped[outside] <- TRUE
      series <- split(seq_len(nrow(d)), interaction(match(d$seq_id, unique(d$seq_id)),
        match(d$group, unique(d$group)), drop = TRUE))
      count <- if (isTRUE(layout$collinear)) 2L else 16L
      for (rows in series) {
        runs <- split(rows[usable[rows]], cumsum(!usable[rows])[usable[rows]])
        for (run in runs) {
          if (length(run) < 2L) { reason[run] <- "isolated_sample"; next }
          seq <- d$seq_id[run[1L]]
          is_pt_seq <- ggchord_cell_width(seq, ref) == 0
          v <- ggchord_track_path_samples(
            ggchord_residue_center(d$pos[run], continuous = is_pt_seq),
            mapped[run], run, count, ref$piecewise[[seq]])
          pos_proj <- v$x; val_all <- v$y; sources <- v$rows
          if (isTRUE(p$closed) && length(run) == length(rows) && all(usable[rows])) {
            seam <- seq(d$pos[run[length(run)]], d$pos[run[1L]] + ref$lens[[seq]], length.out = 24L)
            seam_val <- seq(mapped[run[length(run)]], mapped[run[1L]], length.out = 24L)
            pos_proj <- c(pos_proj, ggchord_residue_center(seam, continuous = is_pt_seq) %% ref$lens[[seq]])
            val_all <- c(val_all, seam_val)
            sources <- c(sources, rep(run[length(run)], length(seam)))
          }
          add(at_value(pos_proj, seq, val_all), sources, seq, "track_line")
        }
      }
    } else {
      is_cov <- identical(p$native_stat, "coverage")
      a_col <- if (is_cov) d$window_start else d$start
      z_col <- if (is_cov) d$window_end else d$end
      seq_col <- d$seq_id
      n_pts_iv <- if (isTRUE(layout$collinear)) 2L else if (ggchord_opt("opt_adaptive_vertices", TRUE)) {
        max_span <- max(abs(z_col - a_col) / pmax(unname(ref$lens[seq_col]), 1), na.rm = TRUE)
        if (is.finite(max_span)) max(2L, min(32L, as.integer(ceiling(max_span * 180)) + 1L)) else 32L
      } else 32L
      t_iv <- seq(0, 1, length.out = n_pts_iv)
      baseline <- if (p$track_kind == "bar") ggchord_track_fraction(sc, sc$transform(p$baseline)) else 0
      loc_type <- p$location_type %||% c("start", "end")
      pos_list <- list(); val_list <- list(); grp_list <- integer(); src_list <- integer(); seq_list <- character()
      for (j in seq_len(nrow(d))) {
        if (is.na(mapped[j])) next
        seq <- seq_col[j]; len <- ref$lens[[seq]]
        is_pt_j <- is_pt[j]; min_j <- min_pos[j]
        a <- a_col[j]; z <- z_col[j]
        if ((min(a, z) < min_j || max(a, z) > len) && p$bounds == "error") ggchord_stop("Track interval outside sequence length")
        if (max(a, z) < min_j || min(a, z) > len) { reason[j] <- "outside_window"; next }
        if (min(a, z) < min_j || max(a, z) > len) { a <- max(min_j, min(a, len)); z <- max(min_j, min(z, len)); clipped[j] <- TRUE }
        if (a > z && !isTRUE(layout$circular)) ggchord_stop("Origin-crossing track intervals require circular coordinates or explicit window splitting")
        pieces <- if (a > z) list(c(a, len), c(min_j, z)) else list(c(a, z))
        for (part in pieces) {
          edges <- ggchord_cell_edge(part, loc_type, continuous = is_pt_j)
          if (edges[2L] <= edges[1L]) ggchord_stop("Track interval needs positive width")
          pos <- edges[1L] + t_iv * (edges[2L] - edges[1L])
          group <- group + 1L
          k <- length(pos_list) + 1L
          pos_list[[k]] <- c(pos, rev(pos))
          val_list[[k]] <- c(rep(baseline, n_pts_iv), rep(mapped[j], n_pts_iv))
          grp_list[k] <- group; src_list[k] <- j; seq_list[k] <- seq
        }
      }
      if (length(pos_list)) {
        n_v <- 2L * n_pts_iv
        n_poly <- length(pos_list)
        all_pos <- unlist(pos_list, use.names = FALSE)
        all_val <- unlist(val_list, use.names = FALSE)
        all_seq <- rep(seq_list, each = n_v)
        xy_all <- matrix(NA_real_, nrow = length(all_pos), ncol = 2L)
        for (rows_s in split(seq_along(all_pos), all_seq)) {
          xy_all[rows_s, ] <- at_value(all_pos[rows_s], all_seq[rows_s[1L]], all_val[rows_s])
        }
        geometry <- list(list2DF(list(
          x = xy_all[, 1L], y = xy_all[, 2L],
          group = rep(grp_list, each = n_v),
          source_row = rep(src_list, each = n_v),
          seq_id = all_seq,
          track_id = rep(id, length(all_pos)),
          label = rep(NA_character_, length(all_pos)),
          .component = rep("track_poly", length(all_pos))
        )))
      }
    }
    out <- if (length(geometry)) ggchord_rbind_fill(geometry) else ggchord_empty_track_geometry()
    registry[[owner]] <- list(track = ggchord_attach_input_columns(out, d))
    inputs[[owner]] <- list(track = d)
    diagnostics[[owner]] <- data.frame(layer_id = rep(owner, nrow(d)), track_id = rep(id, nrow(d)),
      source_row = seq_len(nrow(d)), seq_id = d$seq_id,
      retained = seq_len(nrow(d)) %in% out$source_row,
      reason = reason, coordinate_clipped = clipped,
      baseline = rep(if (p$track_kind == "bar") p$baseline else NA_real_, nrow(d)), stringsAsFactors = FALSE)
  }
  obstacle <- band_table
  if (!NROW(obstacle)) obstacle <- data.frame(seq_id = character(), normal_min = numeric(),
    normal_max = numeric(), mapper_sign = numeric(), track_id = character())
  obstacle$start <- ggchord_local_origin(obstacle$seq_id, ref); obstacle$end <- unname(ref$lens[obstacle$seq_id])
  if (!isTRUE(layout$collinear)) {
    low <- pmin(obstacle$normal_min * obstacle$mapper_sign, obstacle$normal_max * obstacle$mapper_sign)
    high <- pmax(obstacle$normal_min * obstacle$mapper_sign, obstacle$normal_max * obstacle$mapper_sign)
    obstacle$normal_min <- low; obstacle$normal_max <- high
  }
  obstacle$side <- ifelse(obstacle$normal_min >= 0, "positive", ifelse(obstacle$normal_max <= 0, "negative", "both"))
  obstacle$priority <- rep(1, nrow(obstacle)); obstacle$source_layer <- if (nrow(obstacle)) paste0("track:", obstacle$track_id) else character()
  layout$track_registry <- band_table; layout$track_scales <- scales
  layout$ring_domains <- ring_domains
  layout$track_band_polygons <- band_polygons
  layout$track_obstacles <- obstacle[names(ggchord_empty_obstacles())]
  layout$track_diagnostics <- ggchord_rbind_fill(diagnostics)
  layout$track_statistics <- setNames(data,
    vapply(layers, function(l) l$ggchord_layer_id, character(1)))
  layout$track_source_data <- setNames(lapply(seq_along(layers), function(i)
    layers[[i]]$ggchord_params$track_sources %||% data[[i]]),
    vapply(layers, function(l) l$ggchord_layer_id, character(1)))
  list(layout = layout, registry = registry, inputs = inputs)
}

# Each endpoint has a local projection. All other axis decisions, including
# physical text offsets, come from the same trained scale and guide.
ggchord_track_axis_geometry <- function(sc, id, seq, style, point, tangent, screen_tangent,
                                        width_mm = NULL) {
  guide <- sc$ggchord_track_axis_guide
  breaks <- sc$get_breaks()
  labels <- sc$get_labels(breaks)
  fractions <- ggchord_track_fraction(sc, breaks)
  keep <- is.finite(fractions) & fractions >= 0 & fractions <= 1
  fractions <- fractions[keep]; labels <- labels[keep]
  minor <- if (isTRUE(guide$params$minor.ticks))
    ggchord_track_fraction(sc, setdiff(sc$get_breaks_minor(b = breaks[keep]), breaks)) else numeric()
  minor <- minor[is.finite(minor) & minor >= 0 & minor <= 1]
  marks <- c(fractions, minor)
  limits <- c(0, 1)
  cap <- guide$params$cap %||% "none"
  if (length(marks)) {
    if (cap %in% c("both", "lower")) limits[1L] <- min(marks)
    if (cap %in% c("both", "upper")) limits[2L] <- max(marks)
  }
  ends <- point(limits)
  ticks <- point(marks)
  label_extent <- ggchord_track_axis_extent(labels, style$axis_text_params, screen_tangent)
  text_distance <- if (style$text_offset_locked) style$text_offset_mm else max(style$text_offset_mm, label_extent + 1)
  label_points <- ticks[seq_along(fractions), , drop = FALSE] +
    matrix(rep(as.numeric(tangent) * text_distance,
      length(fractions)), ncol = 2L, byrow = TRUE)
  line <- data.frame(x = ends[, 1], y = ends[, 2], group = -1L,
    source_row = NA_integer_, seq_id = seq, track_id = id, label = NA_character_,
    .component = "track_axis_line")
  tick <- text <- ggchord_empty_track_geometry()
  if (length(marks)) {
    lengths <- c(rep(style$tick_length_mm, length(fractions)),
      rep(style$minor_tick_length_mm, length(minor)))
    tip <- ticks + outer(lengths, as.numeric(tangent))
    tick <- data.frame(x = ticks[, 1L], y = ticks[, 2L], xend = tip[, 1L], yend = tip[, 2L],
      group = -seq_along(marks), source_row = NA_integer_, seq_id = seq,
      track_id = id, label = NA_character_, .component = "track_axis_tick")
  }
  if (length(labels)) text <- data.frame(x = label_points[, 1], y = label_points[, 2],
    group = -seq_along(fractions) - 1L, source_row = NA_integer_, seq_id = seq,
    track_id = id, label = as.character(labels), .component = "track_axis_text")
  # Keep the trained positions and ticks. Only automatic labels may be
  # thinned; give the two ends priority when both fit on the physical band.
  if (!is.null(width_mm) && length(labels) > 1L && is_waiver(sc$breaks) &&
      is.null(sc$n.breaks) && is_waiver(sc$labels) && !isTRUE(style$axis_check_overlap)) {
    distance <- width_mm * fractions
    spacing <- 2 * ggchord_track_axis_extent(labels, style$axis_text_params,
      c(-screen_tangent[2L], screen_tangent[1L]))
    ord <- order(distance)
    if (is.finite(spacing) && any(diff(distance[ord]) < spacing)) {
      first <- last <- ord[1L]
      end <- ord[length(ord)]
      shown <- seq_along(labels) == first
      if (distance[end] - distance[first] >= spacing) {
        shown[end] <- TRUE
        # Leave a little clearance for glyphs that exceed their measured boxes.
        spacing <- 1.1 * spacing
        for (j in ord[-c(1L, length(ord))]) {
          if (distance[j] - distance[last] >= spacing && distance[end] - distance[j] >= spacing) {
            shown[j] <- TRUE
            last <- j
          }
        }
      }
      text <- text[shown, , drop = FALSE]
    }
  }
  guide_title <- if (is.null(guide)) waiver() else guide$params$title
  title <- if (!is_waiver(guide_title)) guide_title else
    if (is_waiver(sc$name)) id else as.character(sc$name)
  if (length(title) && !is.na(title) && nzchar(title)) {
    unit <- sc$ggchord_track_unit
    if (!is.null(unit) && nzchar(unit)) title <- paste0(title, " (", unit, ")")
    title_extent <- ggchord_track_axis_extent(title, style$axis_title_params, screen_tangent)
    title_distance <- if (style$title_offset_locked) style$title_offset_mm else
      max(style$title_offset_mm, text_distance + label_extent + title_extent + 1)
    value <- point(.5) + tangent * title_distance
    title_row <- data.frame(x = value[1, 1], y = value[1, 2], group = -1000L,
      source_row = NA_integer_, seq_id = seq, track_id = id, label = title,
      .component = "track_axis_title")
    text <- ggchord_rbind_fill(list(text, title_row))
  }
  out <- ggchord_rbind_fill(list(line, tick, text))
  out$.axis_hidden <- FALSE
  for (kind in c("line", "tick", "text", "title")) {
    at <- which(out$.component == paste0("track_axis_", kind))
    params <- style[[paste0("axis_", kind, "_params")]]
    out$.axis_hidden[at] <- isTRUE(params$hidden)
    for (name in setdiff(names(params), "hidden")) if (length(params[[name]])) {
      key <- paste0(".axis_", name)
      if (is.null(out[[key]])) out[[key]] <- rep(NA, nrow(out))
      out[[key]][at] <- params[[name]]
    }
  }
  out
}

ggchord_track_ends <- function(position) {
  switch(position, both = c(TRUE, FALSE), start = TRUE, end = FALSE)
}

ggchord_track_axes <- function(layout, registry, plot) {
  axes <- list()
  for (id in names(layout$track_scales)) {
    sc <- layout$track_scales[[id]]
    position <- plot$ggchord$track_bands[[id]]
    chosen <- ggchord_axis_selection(position$axis_sequences,
      plot$ggchord$complete_reference_ids %||% layout$seqs, plot$ggchord$complete_display_instances)
    if (!isTRUE(sc$ggchord_track_axis) || isFALSE(position$axis_show)) next
    bands <- layout$track_registry[layout$track_registry$track_id == id &
      layout$track_registry$domain_status == "trained", , drop = FALSE]
    if (!nrow(bands)) next
    chosen <- chosen %||% if (!is.null(layout$ring_domains[[id]]))
      bands$seq_id[!duplicated(bands$ring_id)] else bands$seq_id[1L]
    bands <- bands[bands$seq_id %in% chosen, , drop = FALSE]
    style <- ggchord_track_axis_style(plot, id)
    for (i in seq_len(nrow(bands))) {
      band <- bands[i, , drop = FALSE]
      if (!is.null(layout$ring_domains[[id]])) sc <- layout$ring_domains[[id]][[band$ring_id]]$scale
      owner <- band$source_layers[[1L]][1L]
      seq <- band$seq_id
      forward <- layout$sequence_reference$orientation[seq] == 1
      if (!isTRUE(layout$collinear)) forward <- forward ==
        !identical(plot$coordinates$reference_direction, "clockwise")
      ends <- ggchord_track_ends(position$axis_position)
      if (length(ends) == 2L && !isTRUE(layout$collinear) &&
          ggchord_closed_reference(layout$sequence_reference$refs[[seq]])) ends <- TRUE
      for (first in ends) {
        anchor <- if (first == forward) 0 else layout$sequence_reference$lens[[seq]]
        point <- function(f) ggchord_track_point(rep(anchor, length(f)), seq,
          band$offset_native + band$direction * f * band$width_native,
          band$offset_mm + band$direction * f * band$width_mm, layout)
        normal <- ggchord_track_frame(anchor, seq, layout)$normal[1L, ]
        tangent <- matrix(c(-normal[2L], normal[1L]) * if (first) 1 else -1, nrow = 1L)
        screen <- ggchord_track_metric_vector(tangent, seq, layout)
        out <- ggchord_track_axis_geometry(sc, id, seq, style, point,
          tangent * ggchord_track_units(screen, layout), screen[1L, ], width_mm = band$width_mm)
        # Separate groups prevent a path joining the axes at opposite ends.
        out$group <- length(axes) + 1L
        axes[[length(axes) + 1L]] <- out
        registry[[owner]]$track <- ggchord_rbind_fill(list(registry[[owner]]$track, out))
      }
    }
  }
  list(registry = registry, axes = ggchord_rbind_fill(axes) %||% data.frame())
}

ggchord_track_rings <- function(plot, seqs) {
  instances <- plot$ggchord$instance_table
  keys <- instances$instance_id
  rings <- instances$ring_id %||% keys
  if (is.null(keys)) return(setNames(seqs, seqs))
  setNames(rings[match(seqs, keys)], seqs)
}

ggchord_ring_domains <- function(plot, layers, data, rings) {
  ids <- vapply(layers, function(layer) layer$ggchord_params$track_id, character(1))
  domains <- list()
  for (id in unique(ids)) {
    sc <- ggchord_track_y_scale(plot, id)
    if (!identical(sc$ggchord_facet_domain, "ring") || !is.null(domains[[id]])) next
    group <- sc$ggchord_track_group %||% id
    members <- which(ids %in% group)
    values <- lapply(members, function(i) {
      d <- data[[i]]
      indices <- split(seq_len(nrow(d)), rings[d$seq_id])
      lapply(indices, function(rows)
        ggchord_track_domain_values(d[rows, , drop = FALSE], layers[[i]]$ggchord_params))
    })
    keys <- unique(unlist(lapply(values, names), use.names = FALSE))
    trained <- setNames(lapply(keys, function(key) {
      v <- unlist(lapply(values, `[[`, key), use.names = FALSE)
      ggchord_train_track_scale(plot, id, v)
    }), keys)
    domains[group] <- rep(list(trained), length(group))
  }
  domains
}

# Evaluate universal scale_for(by = ~ ... / vars(...)) grouping keys per row.
# Leading-dot structural tokens (.seq_id, .instance_id, .track_id, .ring_id, .panel)
# always resolve to engine structural identities; ordinary symbols resolve to
# user data columns (or canonical seq_id/instance_id/track_id if absent from user data).
ggchord_eval_scale_by_keys <- function(by_spec, d, track_id, instance_ids = NULL,
    rings = NULL, panel = 1L, source_data = NULL) {
  n <- nrow(d)
  if (!n) return(character())
  struct_env <- list(
    .seq_id = as.character(d$seq_id),
    .instance_id = as.character(instance_ids %||% d$seq_id),
    .track_id = rep(as.character(track_id), n),
    .ring_id = as.character(if (!is.null(rings)) unname(rings[as.character(d$seq_id)]) else d$seq_id),
    .panel = rep(as.character(panel), n)
  )
  user_cols <- if (!is.null(source_data) && is.data.frame(source_data)) names(source_data) else character()
  reserved_hit <- intersect(names(struct_env), intersect(by_spec$vars, user_cols))
  if (length(reserved_hit)) {
    ggchord_stop(
      "scale_for(by = ...): source data contains reserved structural column '", reserved_hit[1L],
      "'; rename the user column or avoid shadowing engine structural tokens"
    )
  }
  # Explicit conflict guard: never silently overwrite or guess when a bare
  # structural alias (instance_id / track_id / ring_id) also exists in user data.
  bare_aliases <- c("instance_id", "track_id", "ring_id")
  ambig_hit <- intersect(bare_aliases, intersect(by_spec$vars, user_cols))
  if (length(ambig_hit)) {
    nm <- ambig_hit[1L]
    # Allow explicit .data$col disambiguation; reject bare ambiguous symbol
    expr_txt <- if (identical(by_spec$kind, "formula")) {
      paste(deparse(by_spec$formula[[2L]]), collapse = " ")
    } else paste(vapply(by_spec$quosures, function(q) paste(deparse(get_expr(q)), collapse = " "), character(1L)), collapse = " ")
    if (!grepl(paste0("\\.data(\\$|\\[\\[)\\s*['\"]?", nm), expr_txt)) {
      ggchord_stop(
        "scale_for(by = ...): ambiguous grouping variable '", nm,
        "' exists in both user data and engine layout structure; use ~ .", nm,
        " for engine identity or ~ .data$", nm, " for the user data column"
      )
    }
  }
  # Build evaluation data frame: user source columns (mapped via source_rows if aggregated) + d + structural
  eval_df <- d
  if (!is.null(source_data) && is.data.frame(source_data) && nrow(source_data)) {
    extra_cols <- setdiff(names(source_data), names(eval_df))
    if (length(extra_cols) && "source_rows" %in% names(d)) {
      sr <- d$source_rows
      first_idx <- vapply(sr, function(v) if (length(v)) as.integer(v[1L]) else NA_integer_, integer(1L))
      for (col in extra_cols) {
        eval_df[[col]] <- source_data[[col]][first_idx]
      }
    }
  }
  for (nm in names(struct_env)) eval_df[[nm]] <- struct_env[[nm]]
  for (nm in bare_aliases) {
    if (!nm %in% names(eval_df)) eval_df[[nm]] <- struct_env[[paste0(".", nm)]]
  }

  eval_one <- function(expr, env) {
    val <- tryCatch(
      rlang::eval_tidy(expr, data = eval_df, env = env),
      error = function(e) ggchord_stop("scale_for(by = ...): failed to evaluate grouping expression: ", conditionMessage(e))
    )
    if (length(val) == 1L) val <- rep(val, n)
    if (length(val) != n)
      ggchord_stop("scale_for(by = ...): grouping expression must return length 1 or nrow(data)")
    as.character(val)
  }

  parts <- if (identical(by_spec$kind, "formula")) {
    env <- environment(by_spec$formula) %||% baseenv()
    # Split `+` terms so ~ a + b evaluates each variable cleanly as composite key
    split_terms <- function(expr) {
      if (is.call(expr) && identical(expr[[1L]], quote(`+`))) {
        c(split_terms(expr[[2L]]), split_terms(expr[[3L]]))
      } else list(expr)
    }
    lapply(split_terms(by_spec$formula[[2L]]), eval_one, env = env)
  } else {
    lapply(by_spec$quosures, function(q) eval_one(q, env = rlang::quo_get_env(q)))
  }
  if (length(parts) == 1L) parts[[1L]] else do.call(paste, c(parts, list(sep = "\r")))
}

ggchord_grouped_track_domains <- function(plot, layers, data, instance_ids_list = NULL,
    rings = NULL, panel = 1L) {
  ids <- vapply(layers, function(layer) layer$ggchord_params$track_id, character(1))
  domains <- list()
  for (id in unique(ids)) {
    sc <- ggchord_track_y_scale(plot, id)
    if (!inherits(sc$ggchord_facet_domain, "ggchord_scale_by") || !is.null(domains[[id]])) next
    by_spec <- sc$ggchord_facet_domain
    group <- sc$ggchord_track_group %||% id
    members <- which(ids %in% group)
    row_keys <- vector("list", length(layers))
    values_by_member <- list()
    for (i in members) {
      d <- data[[i]]
      if (layers[[i]]$ggchord_params$track_kind == "tile") next
      inst_i <- if (!is.null(instance_ids_list)) instance_ids_list[[i]] else NULL
      keys_i <- ggchord_eval_scale_by_keys(by_spec, d, ids[i],
        instance_ids = inst_i, rings = rings, panel = panel,
        source_data = layers[[i]]$ggchord_params$track_sources)
      row_keys[[i]] <- keys_i
      indices <- split(seq_len(nrow(d)), keys_i)
      values_by_member[[length(values_by_member) + 1L]] <- lapply(indices, function(rows)
        ggchord_track_domain_values(d[rows, , drop = FALSE], layers[[i]]$ggchord_params))
    }
    all_keys <- unique(unlist(lapply(values_by_member, names), use.names = FALSE))
    trained <- setNames(lapply(all_keys, function(key) {
      v <- unlist(lapply(values_by_member, `[[`, key), use.names = FALSE)
      ggchord_train_track_scale(plot, id, v)
    }), all_keys)
    entry <- list(scales = trained, row_keys = row_keys)
    for (gid in group) domains[[gid]] <- entry
  }
  domains
}
