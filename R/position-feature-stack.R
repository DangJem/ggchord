# Measure the inward extent of the displayed axis before placing features.
# Movable parallel labels use the same adjacent-to-backbone channel as the
# final axis resolver. Explicit positions keep their measured extent.
ggchord_circular_axis_inner_limit <- function(limit, ticks, plot, units_per_mm) {
  if (!nrow(ticks)) return(limit)
  edge <- limit
  tick_radius <- sqrt(ticks$x1^2 + ticks$y1^2)
  for (major in c(TRUE, FALSE)) {
    element <- ggchord_theme_element(plot,
      if (major) "ggchord.axis.ticks" else "ggchord.axis.minor.ticks")
    if (!inherits(element, "element_line")) next
    at <- ticks$is_major == major
    reach <- tapply(tick_radius[at] - (element$linewidth %||% 0) * units_per_mm / 2,
      ticks$seq_id[at], min)
    limit[names(reach)] <- pmin(limit[names(reach)], reach)
  }
  if (!inherits(ggchord_theme_element(plot, "ggchord.axis.text"), "element_text"))
    return(limit)
  at <- which(!is.na(ticks$label) & nzchar(ticks$label))
  if (!length(at)) return(limit)
  ticks <- ticks[at, , drop = FALSE]
  text <- transform(ticks, text = label, text_x = label_x, text_y = label_y,
    text_angle = label_angle, hjust = label_hjust, vjust = label_vjust)
  curved <- text$label_along_axis & !(text$.axis_plotmath %in% TRUE)
  units <- units_per_mm * 25.4
  # The distance to a rotated rectangle is the length of its shortest vector
  # to the origin. Taking the nearest corner would underestimate its extent.
  nearest <- function(boxes) {
    ca <- cos(boxes$angle); sa <- sin(boxes$angle)
    x <- abs(boxes$cx * ca + boxes$cy * sa)
    y <- abs(boxes$cx * sa - boxes$cy * ca)
    sqrt(pmax(x - boxes$ow / 2, 0)^2 + pmax(y - boxes$oh / 2, 0)^2)
  }
  depth <- numeric(nrow(text))
  if (any(!curved)) depth[!curved] <- nearest(ggchord_text_boxes(
    text[!curved, , drop = FALSE], units_per_inch = units))
  if (any(curved)) {
    arc <- ggchord_arc_text_layout(text[curved, , drop = FALSE], units_per_inch = units,
      respect_justification = TRUE, boxes_only = TRUE)
    rows <- which(curved)[arc$owners]
    inner <- tapply(nearest(arc$boxes), rows, min)
    outer <- tapply(sqrt(rowSums(ggchord_boxes_corners(arc$boxes)^2)),
      rep(rows, each = 4L), max)
    idx <- as.integer(names(inner))
    movable <- text$.axis_automatic_breaks[idx] %in% TRUE &
      text$.axis_allow_clearance[idx] %in% TRUE & !(text$.axis_offset_explicit[idx] %in% TRUE)
    depth[idx] <- inner
    depth[idx[movable]] <- pmax(inner[movable], edge[text$seq_id[idx[movable]]] -
      .85 * units_per_mm - (outer[movable] - inner[movable]))
  }
  reach <- tapply(depth[is.finite(depth) & depth > 0],
    text$seq_id[is.finite(depth) & depth > 0], min)
  limit[names(reach)] <- pmin(limit[names(reach)], reach)
  limit
}


ggchord_body_allocators <- c("feature_avoid_overlap", "feature_by_category",
  "feature_by_strand", "plasmid_inside", "plasmid_outside", "transcript_lanes")

ggchord_body_controls <- function(strategy) {
  c("position_unit", "position_priority",
    if (strategy %in% c(ggchord_body_allocators, "feature_offset", "feature_follow")) "position_offset",
    if (strategy %in% c(ggchord_body_allocators, "feature_manual_lanes")) "position_lane",
    if (strategy == "feature_by_category") "position_group",
    if (strategy == "reading_frames") "position_frame")
}

ggchord_body_identity <- function(data, source) {
  identity <- ggchord_annotation_identity(data, "interval")
  no_id <- is.na(identity$id)
  identity$key[no_id] <- ggchord_annotation_key(source[no_id],
    (data$.window_source_start %||% data$.source_start %||% data$start)[no_id],
    (data$.window_source_end %||% data$.source_end %||% data$end)[no_id],
    (data$.feature_biological_strand %||% data$strand)[no_id])
  identity
}

# Only the implicit row fallback for plain interval bodies is a view-independent
# layer index. Do not reinterpret supplied lineage or the output of a Stat.
ggchord_body_member_rows <- function(layer, data, rows, expanded = FALSE) {
  p <- layer$ggchord_params
  if (!identical(layer$ggchord_type, "gene_poly") || !isTRUE(p$is_feature)) return(NULL)
  if (!is.null(p$body_member_rows)) return(p$body_member_rows[rows])
  if (expanded || !is.null(p$source_stat) ||
      any(c("source_members", ".biological_source_row", ".source_row",
            ".source_record", ".source_feature", ".source_line") %in% names(data)))
    return(NULL)
  rows
}

ggchord_body_units <- function(data, layer, strategy, layout, metric, member_rows = NULL) {
  caller <- paste0("Layer '", layer, "' position_", strategy)
  ggchord_validate_position_controls(data, ggchord_body_controls(strategy), caller)
  ref <- ggchord_position_references(layout, data$seq_id)
  identity <- ggchord_body_identity(data, ref$source)
  unit <- as.character(data$position_unit %||% rep(NA_character_, nrow(data)))
  invalid <- !is.na(unit) & !nzchar(unit)
  if (any(invalid) || (strategy == "transcript_lanes" && anyNA(unit)))
    ggchord_stop(caller, ": position_unit must identify the transcript or placement unit")
  default_unit <- ggchord_annotation_key("entity", identity$key)
  indistinct <- is.na(identity$id) & is.na(unit)
  if (any(indistinct)) default_unit[indistinct] <- ggchord_annotation_key(
    default_unit[indistinct], (data$.biological_source_row %||% seq_len(nrow(data)))[indistinct])
  unit_id <- ifelse(is.na(unit), default_unit, ggchord_annotation_key("unit", unit))
  key <- ggchord_annotation_key(layer, data$seq_id, ref$instance, unit_id)
  groups <- split(seq_len(nrow(data)), key)
  lapply(groups, function(rows) {
    i <- rows[1L]
    control <- function(field, default = NA) {
      value <- unique(data[[field]][rows])
      if (length(value) > 1L) ggchord_stop(caller, ": unit '", unit_id[i],
        "' has conflicting ", field, " at source rows ",
        paste(identity$source_row[rows], collapse = ", "))
      if (length(value) && !is.na(value[1L])) value[1L] else default
    }
    frame <- control("position_frame", NA_real_)
    strand <- as.character((data$.feature_biological_strand %||% data$strand)[rows])
    if (strategy == "reading_frames" && (is.na(frame) ||
        any(strand == if (frame > 0) "-" else "+")))
      ggchord_stop(caller, ": missing or strand-incompatible frame for unit '", unit_id[i], "'")
    start <- (data$.window_source_start %||% data$.source_start %||% data$start)[rows]
    end <- (data$.window_source_end %||% data$.source_end %||% data$end)[rows]
    members <- data$source_members[rows] %||% as.list(
      (data$.biological_source_row %||% member_rows %||% identity$source_row)[rows])
    list(id = key[i], entity = unique(ifelse(is.na(identity$id[rows]),
        identity$key[rows], identity$id[rows])),
      canonical = unique(identity$key[rows]), ambiguous = any(identity$ambiguous[rows]),
      start = min(start), end = max(end), data = data[rows, , drop = FALSE],
      rows = rows, members = unique(unlist(members, use.names = FALSE)),
      layer = layer, sid = as.character(data$seq_id[i]), source = ref$source[i],
      instance = ref$instance[i], source_bounds = data.frame(start = start, end = end,
        strand = strand), strand = unique(strand),
      half = max(data$.feature_clearance_width[rows] %||% 0) / (2 * metric),
      pin = as.integer(control("position_lane", NA_integer_)),
      category = as.character(control("position_group", NA_character_)),
      priority = control("position_priority", 0), frame = frame,
      shift = control("position_offset", NA_real_), contour_cache = new.env(parent = emptyenv()))
  })
}

ggchord_body_partition <- function(unit, strategy, settings) {
  if (strategy == "reading_frames") return(if (unit$frame > 0) "positive" else "negative")
  if (strategy == "feature_by_category") {
    if (is.na(unit$category) || !nzchar(unit$category))
      ggchord_stop("Layer '", unit$layer, "': missing position_group for unit ", unit$id)
    return(unit$category)
  }
  if (strategy != "feature_by_strand") return(settings$side %||% NA_character_)
  side <- unique(unname(c("+" = "positive", "-" = "negative",
    "." = settings$neutral, "+/-" = settings$bidirectional)[unit$strand]))
  if (length(side) != 1L || is.na(side) || side == "error")
    ggchord_stop("Layer '", unit$layer, "': incompatible biological strand in unit ", unit$id)
  side
}

# Preserve the seam by unwrapping explicit ordered runs in their source turn.
# In the absence of such evidence, a span follows the linear order of source
# coordinates. A wrapped span cannot mix independently wrapped members.
ggchord_body_parts <- function(unit, ref, collision, offset, padding, metric) {
  # On non-circular references the along-path conversion does not change
  # with normal offset. The same source footprint serves every trial lane.
  key <- if (!ref$circle) paste0("interval:", collision, ":", sprintf("%a", padding))
  if (!is.null(key) && !is.null(unit$contour_cache[[key]]))
    return(unit$contour_cache[[key]])
  data <- unit$data
  n <- nrow(data)
  len <- ref$length
  period <- ref$periodic
  is_cont <- ggchord_is_continuous_unit(ref$layout$seq_unit %||% ref$layout$sequence_reference$seq_unit)
  origin <- if (is_cont) 0 else 1
  runs <- lapply(seq_len(n), function(i) {
    parts <- data$.feature_runs[[i]]
    if (!NROW(parts)) parts <- data[i, c("start", "end"), drop = FALSE]
    xy <- as.matrix(parts[c("start", "end")])
    if (period) {
      wrapped <- xy[, 1L] > xy[, 2L]
      xy[wrapped, 2L] <- xy[wrapped, 2L] + len
      if (data$start[i] > data$end[i]) {
        next_turn <- xy[, 1L] < data$start[i]
        xy[next_turn, ] <- xy[next_turn, , drop = FALSE] + len
      } else if (nrow(xy) > 1L && min(xy[, 1L]) == origin &&
          max(xy[, 2L]) == len && (isTRUE(data$origin_spanning[i]) ||
            isTRUE(data$cross_origin[i]) || isTRUE(data$crosses_origin[i]) ||
            ggchord_segments_cross_seam(data$segments[[i]], len, is_cont))) {
        old <- xy[, 1L] < len / 2
        xy[old, ] <- xy[old, , drop = FALSE] + len
      }
    }
    if (!is_cont) {
      if (isTRUE(data$.feature_full_cells[i])) xy[, 1L] <- xy[, 1L] - 1 else
        xy <- ggchord_residue_center(xy)
    }
    shape <- data$.feature_shape[i] %||% "block"
    if (collision == "geometry" && shape %in% ggchord_midpoint_shapes) {
      mid <- rowMeans(xy)
      size <- (data$.feature_width[i] %||% 0) / metric
      profile <- data$.feature_profile[[i]]
      reach <- switch(shape,
        diamond = .34 * (profile$head_width %||% size),
        lollipop = if (is.null(profile$head_width)) .58 * size else profile$head_width / 2,
        point = (profile$head_width %||% size) / 2,
        tick = 0)
      reach <- reach * ref$rate(offset)
      if (shape == "diamond") {
        span <- xy[, 2L] - xy[, 1L]
        reach <- ifelse(span > 0, pmin(span / 2, pmax(reach, span * .22)), reach)
      }
      xy <- cbind(mid - reach, mid + reach)
    }
    xy
  })
  xy <- do.call(rbind, runs)
  if (collision == "span") {
    if (period && n > 1L && any(xy[, 2L] > len)) {
      low <- min(xy[xy[, 2L] > len, 1L])
      high <- max(xy[, 2L] - len)
      separate <- xy[, 1L] < low & xy[, 2L] <= len
      if (any(separate & xy[, 1L] <= high & xy[, 2L] > high))
        ggchord_stop("Layer '", unit$layer, "': ambiguous circular span for unit ", unit$id)
      xy[separate & xy[, 2L] <= high, ] <- xy[separate & xy[, 2L] <= high, , drop = FALSE] + len
    }
    xy <- matrix(c(min(xy[, 1L]), max(xy[, 2L])), nrow = 1)
  }
  if (collision == "geometry")
    padding <- padding + max(unit$data$.position_outline_mm %||% 0) / 2
  padding <- padding * ref$rate(offset)
  xy <- xy + rep(c(-padding, padding), each = nrow(xy))
  if (!period) {
    if (!is.null(key)) unit$contour_cache[[key]] <- xy
    return(xy)
  }
  do.call(rbind, lapply(seq_len(nrow(xy)), function(i) {
    width <- diff(xy[i, ])
    if (width >= len) return(matrix(c(0, len), nrow = 1))
    start <- xy[i, 1L] %% len
    finish <- start + width
    if (finish > len) rbind(c(start, len), c(0, finish - len)) else
      matrix(c(start, finish), nrow = 1)
  }))
}

ggchord_body_reference <- function(layout, sid, metric, normal_axis) {
  ref <- layout$sequence_reference
  path <- layout$seq_arcs[[sid]]
  path_length <- sum(sqrt(diff(path$x)^2 + diff(path$y)^2))
  physical_axis <- if (isTRUE(layout$collinear)) {
    if (identical(layout$seq_axis, "vertical")) "y" else "x"
  }
  along <- ggchord_units_per_mm(physical_axis)
  circle <- isTRUE(ref$refs[[sid]]$circle)
  radius <- if (circle) unname(ref$radius[sid]) else NA_real_
  radians <- abs(ref$ends[sid] - ref$starts[sid])
  len <- unname(ref$lens[sid])
  list(length = len, periodic = circle && ggchord_closed_reference(ref$refs[[sid]]),
    layout = layout, normal_axis = normal_axis, along_metric = along,
    units = if (isTRUE(layout$collinear)) c(along, metric) else rep(metric, 2L),
    circle = circle, radius = radius / metric, metric = metric,
    angle = function(pos) {
      fraction <- pos / len
      if (ref$orientation[[sid]] != 1) fraction <- 1 - fraction
      unname(ref$starts[sid]) + (layout$rotation %||% 0) * pi / 180 +
        fraction * unname(ref$ends[sid] - ref$starts[sid])
    },
    rate = function(offset) {
      effective_length <- if (circle) radians * max(metric / 1000, radius + offset * metric) else
        max(along / 1000, path_length)
      len / effective_length * if (circle) metric else along
    })
}

ggchord_body_overlap <- function(parts, other) {
  if (!NROW(parts) || !NROW(other)) return(FALSE)
  # Large compound features can have hundreds of disjoint parts. For an
  # inclusive interval query, the greatest right endpoint among intervals
  # starting at or before the query end is sufficient to establish overlap.
  if (min(nrow(parts), nrow(other)) >= 16L &&
      as.double(nrow(parts)) * nrow(other) >= 4096 &&
      all(is.finite(parts)) && all(is.finite(other))) {
    if (nrow(other) > nrow(parts)) {
      tmp <- other
      other <- parts
      parts <- tmp
    }
    at <- order(other[, 1L])
    last <- findInterval(parts[, 2L], other[at, 1L])
    return(any(c(-Inf, cummax(other[at, 2L]))[last + 1L] >= parts[, 1L]))
  }
  any(outer(parts[, 1L], other[, 2L], "<=") & outer(parts[, 2L], other[, 1L], ">="))
}

# Use the same profile templates and display runs as the drawing path.
# Keep paths open so a lollipop stem or a zero-length mark does not gain a
# spurious filled polygon during collision checking.
ggchord_body_display_runs <- function(unit, ref) {
  rows <- unit$contour_cache$render_runs
  if (!is.null(rows)) return(rows)
  layout <- ref$layout
  rows <- ggchord_expand_feature_render_runs(unit$data,
    lengths = if (isTRUE(layout$collinear)) NULL else layout$sequence_reference$lens,
    circular = isTRUE(layout$circular),
    continuous = ggchord_is_continuous_unit(layout$seq_unit %||% layout$sequence_reference$seq_unit))
  unit$contour_cache$render_runs <- rows
  rows
}

ggchord_body_native_contours <- function(unit, center, ref, cache_trial = TRUE) {
  key <- sprintf("%.17g", center)
  if (exists(key, envir = unit$contour_cache, inherits = FALSE))
    return(unit$contour_cache[[key]])
  layout <- ref$layout
  id <- unit$sid
  sequence <- layout$sequence_reference
  linear <- unit$contour_cache$linear_outline
  if (!is.null(linear)) {
    normal <- unname(sequence$y[id]) + center * ref$metric
    # Reconstruct each vertex with the same operations as the drawing path.
    # Ordinary linear contours differ only in their normal translation.
    output <- lapply(linear, function(part) {
      xy <- if (isTRUE(part$point)) {
        cbind(part$angle, normal + part$radius)
      } else {
        xy <- cbind(x = part$angle, y = normal + part$radius - 1)
        attr(xy, "part") <- part$part
        attr(xy, "paint") <- part$paint
        xy
      }
      list(xy = xy, closed = nrow(xy) > 2L && !identical(part$paint, "path"),
        stroke = part$stroke)
    })
    if (cache_trial) unit$contour_cache[[key]] <- output
    return(output)
  }
  lens <- sequence$lens
  curve <- sequence$refs[[id]]
  circular <- isTRUE(layout$circular)
  continuous <- circular && ggchord_closed_reference(curve)
  is_cont <- ggchord_is_continuous_unit(layout$seq_unit %||% sequence$seq_unit)
  if (!is.null(curve)) curve$periodic <- continuous
  rows <- ggchord_body_display_runs(unit, ref)
  stroke <- max(unit$data$.position_outline_mm %||% 0)
  output <- list()
  # Midpoint/stem symbols can change with their distance from the backbone.
  # Retain their existing per-centre generation, including mixed units.
  linear <- if (isTRUE(layout$collinear) &&
      !any(rows$.feature_shape %in% ggchord_midpoint_shapes)) list()
  for (i in seq_len(nrow(rows))) {
    gene <- rows[i, , drop = FALSE]
    strand <- as.character(gene$strand)
    biological <- gene$.feature_biological_strand %||% strand
    both <- identical(biological, "+/-")
    shape <- as.character(gene$.feature_shape %||% "arrow_block")
    width <- gene$.feature_width
    pieces <- ggchord_feature_intervals(gene$start, gene$end, lens[id], strand,
      circular = circular, continuous = continuous, full_cells = isTRUE(gene$.feature_full_cells),
      row = gene, continuous_domain = is_cont)
    cut <- ggchord_feature_cut_ends(gene)
    for (j in seq_along(pieces)) {
      piece <- pieces[[j]]
      start_head <- !cut$tail && j == 1L && isTRUE(gene$.feature_draw_start_head %||% both)
      head <- !cut$head && piece$draw_head && isTRUE(gene$.feature_draw_head %||% TRUE)
      point <- (!isTRUE(gene$.feature_full_cells) || is_cont) && gene$start == gene$end &&
        !shape %in% ggchord_midpoint_shapes
      if (isTRUE(layout$collinear)) {
        x <- ggchord_collinear_x(c(piece$start, piece$end), id, sequence)
        backbone <- unname(sequence$y[id])
        normal <- backbone + center * ref$metric
        template_key <- paste0("template:", i, ":", j)
        parts <- if (point) list(cbind(rep(x[1L], 2L), normal + c(-.5, .5) * width)) else
          ggchord_collinear_feature_parts(shape, x[1L], x[2L], normal, width,
            backbone, list(feature_normal_axis = ref$normal_axis),
            head_width = gene$.feature_head_width,
            head_length = gene$.feature_head_length %||% (2 * ref$along_metric),
            short = gene$.feature_short %||% "shrink", draw_head = head,
            draw_start_head = start_head, bidirectional = both,
            profile = gene$.feature_profile[[1L]],
            nominal_width = gene$.feature_nominal_width, draw_tail = !cut$tail,
            template_cache = unit$contour_cache,
            template_key = template_key)
        if (!is.null(linear)) {
          raw <- if (point) list(list(angle = rep(x[1L], 2L),
            radius = c(-.5, .5) * width, point = TRUE)) else unit$contour_cache[[template_key]]
          linear <- c(linear, lapply(raw, function(part) {
            part$stroke <- stroke / 2
            part
          }))
        }
      } else {
        interval <- ggchord_feature_angle_interval(piece, lens[id], sequence$orientation[id],
          sequence$starts[id], sequence$ends[id])
        backbone <- unname(sequence$radius[id])
        mid <- mean(interval)
        base <- map_to_curve(mid, backbone, curve)
        delta <- map_to_curve(mid, backbone + 1e-5, curve) - base
        sign <- if (sum(delta * base) >= 0) 1 else -1
        normal <- backbone + sign * center * ref$metric
        if (point) {
          parts <- list(map_to_curve_many(rep(interval[1L], 2L),
            normal + c(-.5, .5) * width, curve))
        } else {
          geometry <- ggchord_feature_geometry(shape, interval[1L], interval[2L], normal,
            width, backbone, curve, arrow_head_length = gene$.feature_head_length %||%
              (2 * ggchord_units_per_mm()),
            arrow_head_width = if (is.finite(gene$.feature_head_width))
              gene$.feature_head_width / width,
            short_feature = gene$.feature_short %||% "shrink",
            end_stroke_mm = if (identical(unit$strategy, "plasmid_inside")) stroke else 0,
            draw_head = head, draw_start_head = start_head, bidirectional = both,
            fixed_body_width = isTRUE(gene$.feature_fixed_body_width),
            profile = gene$.feature_profile[[1L]], nominal_width = gene$.feature_nominal_width,
            along_metric = ggchord_units_per_mm(), normal_metric = ggchord_units_per_mm(),
            draw_tail = j == 1L && !cut$tail)
          parts <- lapply(geometry, function(part) {
            xy <- part$xy %||% map_to_curve_many(part$angle, part$radius, curve)
            attr(xy, "paint") <- part$paint
            xy
          })
        }
        parts <- lapply(parts, function(xy) {
          painted <- attr(xy, "paint")
          xy <- ggchord_rotate_points(xy, layout$rotation %||% 0)
          attr(xy, "paint") <- painted
          xy
        })
      }
      output <- c(output, lapply(parts, function(xy) {
        list(xy = xy, closed = nrow(xy) > 2L && !identical(attr(xy, "paint"), "path"),
          stroke = stroke / 2)
      }))
    }
  }
  if (!is.null(linear)) {
    unit$contour_cache$linear_outline <- linear
    # A fully prepared linear outline supersedes its per-piece templates.
    rm(list = ls(unit$contour_cache, pattern = "^template:"), envir = unit$contour_cache)
  }
  if (cache_trial) unit$contour_cache[[key]] <- output
  output
}

ggchord_body_footprint <- function(parts, units, project = identity) {
  lapply(parts, function(part) {
    xy <- project(part$xy)
    xy[, 1L] <- xy[, 1L] / units[1L]
    xy[, 2L] <- xy[, 2L] / units[2L]
    footprint <- list(xy = xy, closed = part$closed, stroke = part$stroke,
      bounds = c(range(xy[, 1L]), range(xy[, 2L])) + part$stroke * c(-1, 1, -1, 1),
      edges = ggchord_body_path_edges(xy, part$closed))
    if (part$closed)
      footprint$polygon <- list(x = xy[, 1L], y = xy[, 2L])
    footprint
  })
}

ggchord_body_footprint_bbox <- function(fp) {
  if (!length(fp)) return(c(Inf, -Inf, Inf, -Inf))
  b <- fp[[1L]]$bounds
  if (length(fp) > 1L) {
    for (k in 2L:length(fp)) {
      bk <- fp[[k]]$bounds
      if (bk[1L] < b[1L]) b[1L] <- bk[1L]
      if (bk[2L] > b[2L]) b[2L] <- bk[2L]
      if (bk[3L] < b[3L]) b[3L] <- bk[3L]
      if (bk[4L] > b[4L]) b[4L] <- bk[4L]
    }
  }
  b
}

ggchord_body_local_footprint <- function(unit, center, ref, cache_trial = TRUE) {
  units <- ref$units
  key <- sprintf("fp:%.17g:%.17g:%.17g", center, units[1L], units[2L])
  if (!is.null(unit$contour_cache) && exists(key, envir = unit$contour_cache, inherits = FALSE)) {
    return(get(key, envir = unit$contour_cache, inherits = FALSE))
  }
  fp <- ggchord_body_footprint(ggchord_body_native_contours(unit, center, ref, cache_trial), units)
  attr(fp, "bbox") <- ggchord_body_footprint_bbox(fp)
  if (!is.null(unit$contour_cache) && cache_trial)
    assign(key, fp, envir = unit$contour_cache)
  fp
}

ggchord_body_bbox_overlap <- function(a, b) {
  a[1L] < b[2L] - 1e-8 && a[2L] > b[1L] + 1e-8 &&
    a[3L] < b[4L] - 1e-8 && a[4L] > b[3L] + 1e-8
}

ggchord_body_path_edges <- function(xy, closed) {
  end <- if (closed) c(seq.int(2L, nrow(xy)), 1L) else seq.int(2L, nrow(xy))
  start <- seq_along(end)
  x0 <- xy[start, 1L]; y0 <- xy[start, 2L]
  x1 <- xy[end, 1L]; y1 <- xy[end, 2L]
  dx <- x1 - x0; dy <- y1 - y0
  xmin <- pmin(x0, x1); xmax <- pmax(x0, x1)
  ymin <- pmin(y0, y1); ymax <- pmax(y0, y1)
  list(x0 = x0, y0 = y0, x1 = x1, y1 = y1, dx = dx, dy = dy,
    xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
    length2 = pmax(dx^2 + dy^2, 1e-20),
    finite_x = all(is.finite(xmin)) && all(is.finite(xmax)))
}

ggchord_body_contours_overlap <- function(a, b, clearance = 0) {
  expanded <- a$bounds + clearance * c(-1, 1, -1, 1)
  if (!ggchord_body_bbox_overlap(expanded, b$bounds)) return(FALSE)
  if (!is.null(b$polygon) && ggchord_point_in_polygon(a$xy[1L, 1L], a$xy[1L, 2L], b$polygon))
    return(TRUE)
  if (!is.null(a$polygon) && ggchord_point_in_polygon(b$xy[1L, 1L], b$xy[1L, 2L], a$polygon))
    return(TRUE)
  x <- a$edges %||% ggchord_body_path_edges(a$xy, a$closed)
  y <- b$edges %||% ggchord_body_path_edges(b$xy, b$closed)
  stroke <- max(0, a$stroke + b$stroke + clearance)
  distance2 <- function(px, py, dx, dy, length2) {
    fraction <- pmax(0, pmin(1, (px * dx + py * dy) / length2))
    (px - dx * fraction)^2 + (py - dy * fraction)^2
  }
  nx <- length(x$x0); ny <- length(y$x0)
  # Small blocks retain early exits for intersecting outlines. Bound the
  # intermediate edge-pair vectors for long, irregular contours.
  max_block <- max(1L, min(32L, floor(4096 / ny)))
  block <- min(2L, max_block)
  peers <- seq_len(ny)
  indexed <- nx >= 32L && ny >= 96L && isTRUE(x$finite_x) && isTRUE(y$finite_x) && is.finite(stroke)
  if (indexed) {
    order_y <- order(y$xmin)
    left <- y$xmin[order_y]
    right <- y$xmax[order_y]
  }
  start <- 1L
  while (start <= nx) {
    rows <- seq.int(start, min(start + block - 1L, nx))
    start <- start + block
    block <- min(max_block, block * 2L)
    if (indexed) {
      pairs <- ggchord_interval_overlap_pairs(left, right,
        x$xmin[rows] - stroke - 1e-8, x$xmax[rows] + stroke + 1e-8)
      i <- rows[pairs$window]
      j <- order_y[pairs$input]
    } else {
      i <- rep(rows, each = ny)
      j <- rep(peers, length(rows))
    }
    possible <- which(y$xmax[j] > x$xmin[i] - stroke - 1e-8 &
      y$xmin[j] < x$xmax[i] + stroke + 1e-8 &
      y$ymax[j] > x$ymin[i] - stroke - 1e-8 &
      y$ymin[j] < x$ymax[i] + stroke + 1e-8)
    if (!length(possible)) next
    i <- i[possible]; j <- j[possible]
    dx <- x$dx[i]; dy <- x$dy[i]
    ex <- y$dx[j]; ey <- y$dy[j]
    ox <- y$x0[j] - x$x0[i]; oy <- y$y0[j] - x$y0[i]
    if (stroke > 0 && (any(distance2(-ox, -oy, ex, ey, y$length2[j]) < stroke^2 - 1e-10) ||
        any(distance2(x$x1[i] - y$x0[j], x$y1[i] - y$y0[j], ex, ey,
          y$length2[j]) < stroke^2 - 1e-10))) return(TRUE)
    denominator <- dx * ey - dy * ex
    use <- which(abs(denominator) > 1e-10)
    along_x <- (ox[use] * ey[use] - oy[use] * ex[use]) / denominator[use]
    along_y <- (ox[use] * dy[use] - oy[use] * dx[use]) / denominator[use]
    if (any(along_x >= -1e-10 & along_x <= 1 + 1e-10 &
        along_y >= -1e-10 & along_y <= 1 + 1e-10)) return(TRUE)
    if (stroke > 0 && (any(distance2(ox, oy, dx, dy, x$length2[i]) < stroke^2 - 1e-10) ||
        any(distance2(y$x1[j] - x$x0[i], y$y1[j] - x$y0[i], dx, dy,
          x$length2[i]) < stroke^2 - 1e-10))) return(TRUE)
  }
  FALSE
}

ggchord_body_footprints_overlap <- function(a, b, clearance = 0) {
  # A single intersecting pair establishes overlap for a compound body.
  for (x in a) for (y in b)
    if (ggchord_body_contours_overlap(x, y, clearance)) return(TRUE)
  FALSE
}

ggchord_body_local_overlap <- function(unit, center, other, ref, clearance = 0,
    uv = NULL, ov = NULL) {
  if (is.null(uv)) uv <- ggchord_body_local_footprint(unit, center, ref)
  if (is.null(ov)) ov <- ggchord_body_local_footprint(other, other$center, ref)
  ub <- attr(uv, "bbox", exact = TRUE)
  ob <- attr(ov, "bbox", exact = TRUE)
  if (!is.null(ub) && !is.null(ob)) {
    if (ub[1L] - clearance >= ob[2L] - 1e-8 ||
        ub[2L] + clearance <= ob[1L] + 1e-8 ||
        ub[3L] - clearance >= ob[4L] - 1e-8 ||
        ub[4L] + clearance <= ob[3L] + 1e-8) {
      return(FALSE)
    }
  }
  ggchord_body_footprints_overlap(uv, ov, clearance)
}

ggchord_body_error <- function(unit, message) {
  ggchord_abort(paste0("Layer '", unit$layer, "', placement unit '", unit$id, "': ", message),
    class = "ggchord_body_position_error", owner_layer = unit$layer,
    placement_unit_id = unit$id, call = NULL)
}

ggchord_body_fit <- function(unit, center, ref, edge, central, fixed, region,
    clearance = 0, side = 0) {
  lo <- center - unit$half
  hi <- center + unit$half
  eps <- 1e-8
  if (side > 0 && lo < edge[2L] + clearance - eps) return(FALSE)
  if (side < 0 && hi > edge[1L] - clearance + eps) return(FALSE)
  if (ref$circle && lo + ref$radius <= central$circle_mm + eps) return(FALSE)
  if (region == "inside" && (!ref$circle || hi > edge[1L] + eps)) return(FALSE)
  if (region == "outside" && (!ref$circle || lo < edge[2L] - eps)) return(FALSE)
  if (length(fixed) && any(lo < fixed[, 2L] - eps & hi > fixed[, 1L] + eps))
    return(FALSE)
  if (!ref$circle) return(TRUE)
  centre_test <- nrow(central$boxes) && lo + ref$radius < central$radius_mm
  canvas_test <- !is.null(ref$xlim) || !is.null(ref$ylim)
  if (!centre_test && !canvas_test) return(TRUE)
  polygons <- ggchord_body_sector_polygons(unit, ref, center)
  for (polygon in polygons) {
    if (!is.null(ref$xlim) && any(polygon$x * ref$metric < ref$xlim[1L] |
        polygon$x * ref$metric > ref$xlim[2L])) return(FALSE)
    if (!is.null(ref$ylim) && any(polygon$y * ref$metric < ref$ylim[1L] |
        polygon$y * ref$metric > ref$ylim[2L])) return(FALSE)
    if (centre_test) {
      inches <- polygon / 25.4
      if (any(vapply(seq_len(nrow(central$boxes)), function(i)
        ggchord_box_overlaps_feature(central$boxes[i, , drop = FALSE], inches,
          tol = 1e-7), logical(1)))) return(FALSE)
    }
  }
  TRUE
}

# A near-centre or clipped circular body needs two-dimensional checks.
# Include the extrema of each sector and a bounded arc subdivision.
ggchord_body_sector_polygons <- function(unit, ref, center) {
  parts <- ggchord_body_parts(unit, ref, "geometry", center, 0, ref$metric)
  lapply(seq_len(nrow(parts)), function(i) {
    angles <- sort(ref$angle(parts[i, ]))
    cardinal <- (ceiling(angles[1L] / (pi / 2)):floor(angles[2L] / (pi / 2))) * pi / 2
    cardinal <- cardinal[cardinal > angles[1L] & cardinal < angles[2L]]
    arc <- sort(unique(c(cardinal, seq(angles[1L], angles[2L],
      length.out = max(2L, ceiling(diff(angles) / .03) + 1L)))))
    radial <- ref$radius + center
    theta <- c(arc, rev(arc))
    radius <- rep(c(radial - unit$half, radial + unit$half), each = length(arc))
    data.frame(x = cos(theta) * radius, y = sin(theta) * radius)
  })
}

ggchord_body_track_bounds <- function(plot, sid, layout, metric, central) {
  bands <- plot$ggchord$track_bands
  if (!length(bands)) return(NULL)
  active <- Filter(function(x) identical(x$ggchord_type, "track"), plot$layers)
  band_ids <- unique(vapply(active, function(x) x$ggchord_params$track_id, character(1)))
  pieces <- lapply(c("inside", "outside"), function(side) {
    use <- bands[intersect(names(bands), band_ids)]
    use <- Filter(function(x) identical(x$side, side), use)
    if (!length(use)) return(NULL)
    use <- use[order(vapply(use, function(x) x$track_order, numeric(1)))]
    dimensions <- lapply(use, ggchord_track_band_dimensions, seqs = layout$seqs, plot = plot)
    widths <- vapply(dimensions, function(x) x$width$mm[[sid]], numeric(1))
    gaps <- vapply(dimensions, function(x) x$gap$mm[[sid]], numeric(1))
    far <- cumsum(widths + gaps)
    if (side == "inside" && isTRUE(layout$circular)) {
      radius <- layout$backbone_bounds$center[match(sid, layout$backbone_bounds$seq_id)] / metric
      if (tail(far, 1L) >= radius - central)
        ggchord_stop("Track '", tail(names(use), 1L), "': fixed track intersects the centre or its reserved contents")
    }
    if (side == "inside") cbind(-far, widths - far) else cbind(far - widths, far)
  })
  do.call(rbind, pieces)
}

ggchord_body_position_settings <- function(position, data, layout) {
  fields <- names(position$physical)
  values <- lapply(fields, function(field) {
    ggchord_position_values(position, field, data, layout)[1L]
  })
  c(position$settings, setNames(values, fields))
}

ggchord_body_order <- function(units, priority) {
  order(if (priority) -vapply(units, `[[`, numeric(1), "priority") else rep(0, length(units)),
    vapply(units, `[[`, numeric(1), "start"),
    vapply(units, `[[`, numeric(1), "end"),
    vapply(units, function(x) paste(x$canonical, collapse = "/"), character(1)),
    names(units), method = "radix")
}

# Assign an integer lane using the actual offset's local along-path scale.
# Fixed slots are installed before automatic requests. Geometry remains in mm
# until it is handed to the reference projection.
ggchord_body_allocate <- function(units, ref, edge, central, tracks, settings,
    direction, band, occupied, category_capacity = NULL, category_width = NULL,
    assigned = NULL, lane_half = NULL, gutters = NULL) {
  overlap <- settings$overlap %||% "separate"
  pins <- assigned %||% vapply(units, `[[`, integer(1), "pin")
  floors <- vapply(units, function(unit) unit$lane_floor %||% 1L, integer(1))
  hard <- which(!is.na(pins))
  if (length(hard) && any(pins[hard] > settings$max_lanes))
    ggchord_body_error(units[[hard[which(pins[hard] > settings$max_lanes)[1L]]]], "pinned lane exceeds max_lanes")
  width <- max(vapply(units, `[[`, numeric(1), "half"), category_width %||% 0)
  pitch <- 2 * width + settings$lane_gap
  if (pitch <= 0) pitch <- 1e-6
  region <- settings$body_region %||% "unconstrained"
  n_units <- length(units)
  occupied_here <- vector("list", n_units)
  oh_xmin <- numeric(n_units); oh_xmax <- numeric(n_units)
  oh_ymin <- numeric(n_units); oh_ymax <- numeric(n_units)
  oh_lane <- integer(n_units); oh_center <- numeric(n_units); oh_half <- numeric(n_units)
  oh_fp <- vector("list", n_units)
  n_oh <- 0L
  n_occ <- length(occupied)
  if (n_occ) {
    occ_fp <- lapply(occupied, function(other)
      other$footprint %||% ggchord_body_local_footprint(other, other$center, ref))
    occ_bb <- vapply(occ_fp, function(fp) attr(fp, "bbox", exact = TRUE) %||%
      ggchord_body_footprint_bbox(fp), numeric(4L))
    occ_center <- vapply(occupied, `[[`, numeric(1L), "center")
    occ_half <- vapply(occupied, `[[`, numeric(1L), "half")
  }
  use_geometry <- identical(settings$collision, "geometry") && isTRUE(settings$padding == 0)
  compact_false <- identical(settings$compact, FALSE)
  lane_gap <- settings$lane_gap
  # Same-lane conflicts and physical neighbouring lanes are different
  # queries. The normal-axis buckets cover at most a few nominal pitches;
  # even with per-body shifts and compacted widths the exact centre-distance
  # test below still decides which other lanes can collide.
  by_lane <- new.env(parent = emptyenv())
  by_center <- new.env(parent = emptyenv())
  center_indexed <- n_units >= 32L && is.finite(pitch)
  slot_key <- function(value) sprintf("%.0f", value)
  center_bin <- function(center) floor(center / pitch)
  center_rows <- function(center, half) {
    bin <- center_bin(center)
    if (!center_indexed || !is.finite(bin) || abs(bin) > 2^50) return(seq_len(n_oh))
    reach <- half + width + lane_gap
    bounds <- center_bin(center + c(-reach, reach))
    if (any(!is.finite(bounds))) return(seq_len(n_oh))
    bins <- seq.int(bounds[1L] - 1, bounds[2L] + 1)
    sort(unlist(mget(slot_key(bins), by_center, ifnotfound = list(NULL)), use.names = FALSE))
  }
  # Non-compact transcript lanes reserve an entire lane even when there is
  # no along-path overlap. Compress runs of occupied lanes so a new request
  # can begin at the first unreserved lane at or above its floor. Pinned
  # requests and circular centre-boundary diagnostics still use the regular
  # trial path.
  skip_occupied <- compact_false && overlap != "keep" && !ref$circle
  next_lane <- new.env(parent = emptyenv())
  first_free <- function(lane) {
    visited <- character()
    key <- slot_key(lane)
    while (!is.null(next_lane[[key]])) {
      visited <- c(visited, key)
      lane <- next_lane[[key]]
      key <- slot_key(lane)
    }
    for (key in visited) next_lane[[key]] <- lane
    lane
  }
  # Index already placed linear contours on the along axis. Queries use
  # actual bounds (including extensions and outline), then the unchanged
  # two-dimensional and exact contour tests.
  x_range <- if (use_geometry && n_units >= 128L && isTRUE(ref$layout$collinear))
    range(ref$layout$seq_arcs[[units[[1L]]$sid]]$x) / ref$units[1L]
  indexed <- length(x_range) == 2L && all(is.finite(x_range)) && diff(x_range) > 0
  if (indexed) {
    n_bins <- min(128L, ceiling(sqrt(n_units)))
    bin_width <- diff(x_range) / n_bins
    buckets <- vector("list", n_bins)
    bins <- function(lower, upper) {
      if (!all(is.finite(c(lower, upper)))) return(seq_len(n_bins))
      endpoints <- pmin(n_bins, pmax(1L, floor((c(lower, upper) - x_range[1L]) / bin_width) + 1L))
      seq.int(endpoints[1L], endpoints[2L])
    }
  }
  candidates_in_bounds <- function(rows, bbox, gap) {
    if (indexed && length(rows) > 32L) {
      nearby <- bins(bbox[1L] - gap - 1e-8, bbox[2L] + gap + 1e-8)
      rows <- rows[rows %in% unlist(buckets[nearby], use.names = FALSE)]
    }
    rows[which(bbox[1L] - gap < oh_xmax[rows] - 1e-8 &
      bbox[2L] + gap > oh_xmin[rows] + 1e-8 & bbox[3L] - gap < oh_ymax[rows] - 1e-8 &
      bbox[4L] + gap > oh_ymin[rows] + 1e-8)]
  }
  order <- ggchord_body_order(units, settings$order == "priority")
  order <- c(intersect(order, hard), setdiff(order, hard))
  limit <- max(floors + n_units, pins[hard] + n_units,
    category_capacity %||% 0)
  # Keep gaps left by pinned lanes without materializing all empty slots.
  budget <- min(settings$max_lanes, limit)
  for (i in order) {
    unit <- units[[i]]
    shift <- if (is.na(unit$shift)) 0 else unit$shift
    preferred <- if (!is.na(pins[i])) pins[i] else NA_integer_
    lane <- if (is.na(preferred)) floors[i] else preferred
    if (skip_occupied && is.na(preferred)) lane <- first_free(lane)
    side <- direction
    repeat {
      if (lane > budget) ggchord_body_error(unit,
        "no collision-free physical lane within max_lanes or the available space")
      if (direction == 0) {
        index <- ceiling((lane - 1) / 2) * if (lane %% 2L) -1 else 1
        center <- index * pitch + shift
      } else {
        # Slot widths use the largest actual member of an occupied lane.
        # Unused pinned slots retain the nominal pitch without dense arrays.
        before <- as.integer(names(lane_half)) < lane
        adjustments <- 2 * sum(lane_half[before] - width)
        reserve <- sum(gutters[as.integer(names(gutters)) < lane])
        slot_half <- lane_half[[as.character(lane)]] %||% width
        center <- direction * (band + slot_half + (lane - 1) * pitch +
          adjustments + reserve) + shift
      }
      # On a label-driven retry the existing lane assignment is retained.
      # The trial centres still pass every body, track and canvas constraint.
      if (!is.null(unit$retry_center)) center <- unit$retry_center
      fixed <- tracks
      legal <- ggchord_body_fit(unit, center, ref, edge, central, fixed, region,
        settings$clearance, side)
      uv <- NULL
      uv_bbox <- NULL
      if (legal && n_occ) {
        cand <- which(unit$half + occ_half > abs(center - occ_center) + 1e-8)
        if (length(cand)) {
          uv <- ggchord_body_local_footprint(unit, center, ref, cache_trial = FALSE)
          uv_bbox <- attr(uv, "bbox", exact = TRUE)
          cand <- cand[which(uv_bbox[1L] < occ_bb[2L, cand] - 1e-8 &
            uv_bbox[2L] > occ_bb[1L, cand] + 1e-8 & uv_bbox[3L] < occ_bb[4L, cand] - 1e-8 &
            uv_bbox[4L] > occ_bb[3L, cand] + 1e-8)]
        }
        for (j in cand) {
          if (ggchord_body_footprints_overlap(uv, occ_fp[[j]], 0)) {
            legal <- FALSE
            break
          }
        }
      }
      parts <- if (legal && !use_geometry) ggchord_body_parts(unit, ref, settings$collision,
        center, settings$padding, ref$metric) else NULL
      collision <- FALSE
      if (legal && overlap != "keep" && n_oh) {
        same_cand <- by_lane[[slot_key(lane)]] %||% integer()
        if (compact_false && length(same_cand)) {
          collision <- TRUE
        } else if (use_geometry) {
          if (is.null(uv) && length(same_cand)) {
            uv <- ggchord_body_local_footprint(unit, center, ref, cache_trial = FALSE)
            uv_bbox <- attr(uv, "bbox", exact = TRUE)
          }
          for (j in candidates_in_bounds(same_cand, uv_bbox, 0)) {
            if (ggchord_body_footprints_overlap(uv, oh_fp[[j]], 0)) {
              collision <- TRUE
              break
            }
          }
          if (!collision) {
            diff_cand <- center_rows(center, unit$half)
            diff_cand <- diff_cand[which(oh_lane[diff_cand] != lane &
              abs(center - oh_center[diff_cand]) < unit$half + oh_half[diff_cand] + lane_gap - 1e-8)]
            if (is.null(uv) && length(diff_cand)) {
              uv <- ggchord_body_local_footprint(unit, center, ref, cache_trial = FALSE)
              uv_bbox <- attr(uv, "bbox", exact = TRUE)
            }
            for (j in candidates_in_bounds(diff_cand, uv_bbox, lane_gap)) {
              # The nonnegative clearance test includes the zero-clearance
              # containment and edge intersections, so a second exact
              # contour test cannot find an additional collision.
              if (ggchord_body_footprints_overlap(uv, oh_fp[[j]], lane_gap)) {
                collision <- TRUE
                break
              }
            }
          }
        } else {
          # Interval collision modes also use the exact physical distance
          # rejection between lanes. Query only those lanes and the current
          # lane; no contour is needed for an ordinary same-lane span test.
          neighbours <- sort(unique(c(same_cand, center_rows(center, unit$half))))
          for (j in neighbours) {
            other <- occupied_here[[j]]
            gap <- if (lane == oh_lane[j]) 0 else lane_gap
            if (lane != oh_lane[j]) {
              if (abs(center - oh_center[j]) >= unit$half + oh_half[j] + gap - 1e-8) next
              if (gap > 0 && is.null(uv)) {
                uv <- ggchord_body_local_footprint(unit, center, ref, cache_trial = FALSE)
                uv_bbox <- attr(uv, "bbox", exact = TRUE)
              }
              if (gap > 0 && ggchord_body_local_overlap(unit, center, other, ref,
                  clearance = gap, uv = uv, ov = oh_fp[[j]])) {
                collision <- TRUE
                break
              }
            }
            if (ggchord_body_overlap(parts, other$parts)) {
              collision <- TRUE
              break
            }
          }
        }
      }
      if (legal && !collision) break
      if (!is.na(preferred)) ggchord_body_error(unit, "pinned lane conflicts with a body or hard boundary")
      if (direction < 0 && ref$circle && center - unit$half + ref$radius <= central$circle_mm)
        ggchord_body_error(unit, "body cannot fit inside the available circular region")
      lane <- lane + 1
      if (skip_occupied) lane <- first_free(lane)
    }
    if (is.null(uv)) {
      uv <- ggchord_body_local_footprint(unit, center, ref, cache_trial = FALSE)
      uv_bbox <- attr(uv, "bbox", exact = TRUE)
    }
    # Retain an accepted footprint for subsequent placement/reflow passes;
    # rejected circular offsets can otherwise retain quadratic geometry.
    if (is.null(unit$contour_cache$linear_outline)) {
      key <- sprintf("fp:%.17g:%.17g:%.17g", center, ref$units[1L], ref$units[2L])
      unit$contour_cache[[key]] <- uv
    }
    if (use_geometry) parts <- ggchord_body_parts(unit, ref, settings$collision,
      center, settings$padding, ref$metric)
    unit$lane <- as.integer(lane)
    unit$center <- center
    unit$parts <- parts
    unit$footprint <- uv
    unit$actual_parts <- if (use_geometry) parts else
      ggchord_body_parts(unit, ref, "geometry", center, 0, ref$metric)
    unit$region <- region
    units[[i]] <- unit
    n_oh <- n_oh + 1L
    occupied_here[[n_oh]] <- unit
    oh_xmin[n_oh] <- uv_bbox[1L]; oh_xmax[n_oh] <- uv_bbox[2L]
    oh_ymin[n_oh] <- uv_bbox[3L]; oh_ymax[n_oh] <- uv_bbox[4L]
    oh_lane[n_oh] <- as.integer(lane)
    oh_center[n_oh] <- center
    oh_half[n_oh] <- unit$half
    oh_fp[[n_oh]] <- uv
    lane_key <- slot_key(lane)
    by_lane[[lane_key]] <- c(by_lane[[lane_key]], n_oh)
    if (skip_occupied) next_lane[[lane_key]] <- first_free(lane + 1)
    if (center_indexed) {
      bin <- center_bin(center)
      if (!is.finite(bin) || abs(bin) > 2^50) {
        center_indexed <- FALSE
      } else {
        key <- slot_key(bin)
        by_center[[key]] <- c(by_center[[key]], n_oh)
      }
    }
    if (indexed) for (bucket in bins(uv_bbox[1L], uv_bbox[2L]))
      buckets[[bucket]] <- c(buckets[[bucket]], n_oh)
  }
  units
}

ggchord_body_label_demands <- function(plot, inputs, frame, policy) {
  layers <- Filter(function(layer) identical(layer$ggchord_type, "domain_label") &&
    !is.null(layer$ggchord_params$anchor_layer) &&
    layer$ggchord_params$anchor_layer %in% names(inputs), plot$layers)
  demands <- lapply(layers, function(layer) {
    p <- layer$ggchord_params
    owner <- p$anchor_layer
    target <- inputs[[owner]]
    input <- ggchord_resolve_layer_input(layer, ggchord_layer_fallback(layer, plot$ggchord$data))
    if (!NROW(input) || !NROW(target)) return(NULL)
    kind <- ggchord_label_kind(p, input)
    if (kind != "feature") return(NULL)
    layout <- ggchord_resolve_label_policy(p$label_layout, policy$scenario, kind,
      p$anchor_role, "inside", FALSE)$layout
    if (!inherits(layout, "LabelLayoutRepel") || !"inside" %in% c(layout$region, layout$fallback))
      return(NULL)
    rows <- ggchord_label_match(input, target, kind,
      isTRUE(p$anchor_same_source), p$anchor_location, cache = p$role_map_cache)
    text <- as.character(input$label)
    if (!length(text)) return(NULL)
    keep <- !is.na(text) & nzchar(text)
    if (isTRUE(p$anchor_default_data)) keep <- keep & !duplicated(rows)
    if (!any(keep)) return(NULL)
    styles <- ggchord_label_styles(layer, input, plot)
    data <- data.frame(text = text[keep], size = styles$size[keep], family = styles$family[keep],
      fontface = styles$fontface[keep], lineheight = styles$lineheight[keep],
      text_angle = ifelse(is.na(styles$angle[keep]), 0, styles$angle[keep]),
      text_x = 0, text_y = 0)
    boxes <- ggchord_text_boxes(data, units_per_inch = 25.4)
    chosen <- target[rows[keep], , drop = FALSE]
    lens <- unname(frame$sequence_reference$lens[chosen$seq_id])
    anchor <- p$anchor
    if (anchor == "auto") anchor <- if (identical(p$anchor_role, "primer")) "head" else "middle"
    positions <- ggchord_feature_label_position(chosen, lens, anchor,
      chosen$.feature_biological_strand %||% chosen$strand,
      continuous = ggchord_is_continuous_unit(frame$seq_unit %||% frame$sequence_reference$seq_unit))
    candidates <- c(layout$region, layout$fallback)
    earlier <- head(candidates, match("inside", candidates) - 1L)
    data.frame(owner = owner, row = rows[keep], pos = positions$along,
      width = boxes$w, height = boxes$h, padding = layout$padding[1L],
      angle = styles$angle[keep], orientation = layout$orientation,
      may_fit = "on_feature" %in% earlier)
  })
  demands <- ggchord_rbind_fill(demands)
  if (!NROW(demands)) return(list())
  split(demands, demands$owner, drop = TRUE)
}

ggchord_body_lane_gutters <- function(placed, ref, central, settings) {
  by_lane <- split(placed, vapply(placed, `[[`, integer(1), "lane"))
  lanes <- sort(as.integer(names(by_lane)))
  if (length(lanes) < 2L) return(NULL)
  candidates <- head(lanes, -1L)
  demand <- vapply(seq_along(candidates), function(i) {
    lane <- candidates[i]
    inner <- if (!ref$periodic) do.call(rbind,
      lapply(by_lane[[as.character(lanes[i + 1L])]], `[[`, "actual_parts"))
    requests <- lapply(by_lane[[as.character(lane)]], function(unit) {
      labels <- unit$labels
      if (!NROW(labels)) return(NULL)
      rows <- ggchord_body_display_runs(unit, ref)
      length <- rows$end - rows$start
      length[length < 0] <- length[length < 0] + ref$length
      span <- max(length) / ref$rate(unit$center)
      tangent <- ref$angle(labels$pos) + pi / 2
      angle <- labels$angle * pi / 180
      automatic <- is.na(angle)
      defaults <- tangent
      defaults[labels$orientation == "horizontal"] <- 0
      defaults[labels$orientation == "vertical"] <- pi / 2
      normal <- labels$orientation == "normal"
      defaults[normal] <- tangent[normal] - pi / 2
      angle[automatic] <- defaults[automatic]
      angle <- angle - tangent
      width <- abs(cos(angle)) * labels$width + abs(sin(angle)) * labels$height
      height <- abs(cos(angle)) * labels$height + abs(sin(angle)) * labels$width
      # Closed concentric lanes bound the entire text row, even where the
      # next lane has no feature at the label's angle. Estimate competition
      # on the inward row, where the same word subtends a larger angle.
      at <- which(!labels$may_fit | width > span | height > 2 * unit$half)
      if (!length(at)) return(NULL)
      radius <- ref$radius + unit$center - unit$half - height[at] / 2 - labels$padding[at]
      pos <- labels$pos[at]
      footprint <- width[at] + 2 * labels$padding[at]
      if (!ref$periodic) {
        reach <- (footprint / 2 + height[at]) *
          vapply(radius - ref$radius, ref$rate, numeric(1))
        keep <- vapply(seq_along(at), function(j)
          ggchord_body_overlap(matrix(pos[j] + c(-reach[j], reach[j]), nrow = 1L), inner),
          logical(1))
        at <- at[keep]; pos <- pos[keep]; footprint <- footprint[keep]; radius <- radius[keep]
      }
      data.frame(pos = pos, width = footprint,
        pitch = height[at] + labels$padding[at] + .4, radius = pmax(radius, .1))
    })
    labels <- ggchord_rbind_fill(requests)
    if (!NROW(labels)) return(0)
    span <- pmin(.25, labels$width / (4 * pi * labels$radius))
    positions <- (labels$pos / ref$length) %% 1
    starts <- positions - span
    ends <- positions + span
    # Sweep one complete turn, counting each competing label's own
    # physical row height rather than the tallest label in the lane.
    from <- c(starts - 1, starts, starts + 1)
    to <- c(ends - 1, ends, ends + 1)
    angle <- c(from, to, 0)
    pitch <- c(rep(labels$pitch, 3L), -rep(labels$pitch, 3L), 0)
    order <- order(angle, pitch)
    occupied <- angle[order] >= 0 & angle[order] < 1
    max(cumsum(pitch[order])[occupied]) + .1 - settings$lane_gap
  }, numeric(1))
  inner_edge <- min(vapply(placed, function(unit) unit$center - unit$half, numeric(1)))
  available <- ref$radius + inner_edge - central$radius_mm - 1
  if (available <= 0) return(NULL)
  reserve <- pmax(0, pmin(.12 * ref$radius, demand))
  if (sum(reserve) > available) reserve <- reserve * available / sum(reserve)
  setNames(reserve[reserve > 0], candidates[reserve > 0])
}

ggchord_body_pack_lanes <- function(units, ref, edge, central, tracks, settings,
    direction, band, occupied, capacity, category_width) {
  placed <- ggchord_body_allocate(units, ref, edge, central, tracks, settings,
    direction, band, occupied, capacity, category_width)
  # Neutral and category lanes have a common pitch across both sides or
  # trained panels. Only independent one-sided pools compact their lanes.
  if (direction == 0 || !is.null(category_width) || !is.null(units[[1L]]$retry_center)) return(placed)
  lanes <- vapply(placed, `[[`, integer(1), "lane")
  half <- vapply(placed, `[[`, numeric(1), "half")
  widths <- tapply(half, lanes, max)
  widths <- setNames(as.numeric(widths), names(widths))
  reflow <- function(gutters = NULL) {
    tryCatch(ggchord_body_allocate(units, ref, edge, central, tracks, settings, direction,
      band, occupied, capacity, assigned = lanes, lane_half = widths, gutters = gutters),
      ggchord_body_position_error = function(e) NULL)
  }
  if (any(widths < max(half))) placed <- reflow() %||% placed
  if (direction < 0 && ref$circle && identical(settings$body_region, "inside")) {
    gutters <- ggchord_body_lane_gutters(placed, ref, central, settings)
    if (length(gutters)) placed <- reflow(gutters) %||% placed
  }
  placed
}

ggchord_body_category_domain <- function(units, settings, domain_key, domains) {
  observed <- vapply(units, `[[`, character(1), "category")
  trained <- if (settings$domain == "plot") domains[[domain_key]]
  factors <- unique(unlist(lapply(units, function(x) levels(x$data$position_group)),
    use.names = FALSE))
  levels <- settings$levels %||% trained$levels %||% if (length(factors)) factors else
    sort(unique(observed), method = "radix")
  if (length(setdiff(observed, levels))) ggchord_body_error(units[[1L]],
    paste("unknown position_group:", paste(setdiff(observed, levels), collapse = ", ")))
  if (settings$drop) levels <- levels[levels %in% (trained$observed %||% observed)]
  list(levels = levels, capacity = trained$capacity, half = trained$half)
}

ggchord_body_follow <- function(unit, targets, settings, ref, edge, central, tracks) {
  keys <- settings$by
  if (is.null(keys) && unit$ambiguous)
    ggchord_body_error(unit, "ambiguous canonical entity for follow; supply unique matching keys")
  matches <- if (is.null(keys)) {
    vapply(targets, function(x) !x$ambiguous &&
      all(unit$canonical %in% x$canonical), logical(1))
  } else {
    current <- names(keys) %||% unname(keys)
    ggchord_require_columns(unit$data, current, paste0("Follow layer '", unit$layer, "'"))
    from <- do.call(ggchord_annotation_key, unit$data[current])
    if (anyNA(unit$data[current])) ggchord_body_error(unit, "missing follow key")
    vapply(targets, function(x) {
      ggchord_require_columns(x$data, unname(keys), paste0("Follow target '", x$layer, "'"))
      to <- x$data[unname(keys)]
      all(from %in% do.call(ggchord_annotation_key, to[stats::complete.cases(to), , drop = FALSE]))
    }, logical(1))
  }
  same_frame <- vapply(targets, function(x) identical(unit$sid, x$sid), logical(1))
  hit <- which(matches & same_frame)
  if (length(hit) != 1L) ggchord_body_error(unit,
    paste0(if (length(hit)) "ambiguous" else "missing compatible",
      " match in follow target '", settings$layer, "'"))
  target <- targets[[hit]]
  shift <- if (is.na(unit$shift)) settings$offset else unit$shift
  unit$lane <- target$lane
  unit$center <- target$center + shift
  unit$partition <- target$partition
  unit$region <- target$region
  unit$anchor_owner <- target$layer
  unit$anchor_unit_id <- target$id
  if (!ggchord_body_fit(unit, unit$center, ref, edge, central, tracks, unit$region))
    ggchord_body_error(unit, "followed geometry violates a hard boundary")
  unit$actual_parts <- ggchord_body_parts(unit, ref, "geometry", unit$center, 0, ref$metric)
  unit
}

ggchord_body_dependency_order <- function(specs) {
  done <- character()
  visit <- function(id, trail = character()) {
    if (id %in% trail)
      ggchord_stop("Position follow cycle: ", paste(c(trail, id), collapse = " -> "))
    if (id %in% done) return(invisible(NULL))
    target <- specs[[id]]$position$settings$layer
    if (!is.null(target)) {
      if (!target %in% names(specs)) ggchord_stop("Layer '", id,
        "': unknown or incompatible follow target '", target, "'")
      visit(target, c(trail, id))
    }
    done <<- c(done, id)
  }
  for (id in names(specs)) visit(id)
  done
}

ggchord_body_allocate_reference <- function(units, ref, edge, central, tracks,
    policy, order, domains) {
  if (!length(units)) return(units)
  strategies <- vapply(units, `[[`, character(1), "strategy")
  scheduled <- strategies %in% ggchord_body_allocators
  followed <- strategies == "feature_follow"
  fixed <- which(!scheduled & !followed)
  for (i in fixed) {
    unit <- units[[i]]
    strategy <- unit$strategy
    s <- unit$settings
    unit$lane <- NA_integer_
    pair_off <- if (!is.null(unit$data$.pair_offset_mm)) unit$data$.pair_offset_mm[1L] else 0
    if (is.na(pair_off)) pair_off <- 0
    unit$center <- pair_off
    unit$region <- if (strategy == "identity") "backbone" else "unconstrained"
    if (strategy == "feature_offset") unit$center <- pair_off + if (is.na(unit$shift)) s$offset else unit$shift
    if (strategy %in% c("reading_frames", "feature_manual_lanes")) {
      by_layer <- units[fixed][vapply(units[fixed], function(x) x$layer == unit$layer, logical(1))]
      width <- max(vapply(by_layer, `[[`, numeric(1), "half"))
      pitch <- if (is.na(s$lane_pitch)) 2 * width + s$lane_gap else s$lane_pitch
      unit$lane <- if (strategy == "reading_frames") abs(as.integer(unit$frame)) else unit$pin
      if (is.na(unit$lane)) ggchord_body_error(unit, "manual lanes require position_lane")
      sign <- if (unit$partition == "positive") 1 else -1
      unit$center <- sign * (if (sign > 0) edge[2L] else -edge[1L]) +
        sign * (s$clearance + width + (unit$lane - 1L) * pitch)
    }
    if (strategy != "identity" &&
        !ggchord_body_fit(unit, unit$center, ref, edge, central, tracks, unit$region))
      ggchord_body_error(unit, "fixed position violates a hard boundary")
    unit$actual_parts <- ggchord_body_parts(unit, ref, "geometry", unit$center, 0, ref$metric)
    units[[i]] <- unit
  }
  scope <- vapply(units, `[[`, character(1), "scope")
  used <- Filter(function(x) !identical(x$role, "region"), units[fixed])
  bands <- list()
  pools <- split(which(scheduled), scope[scheduled])
  for (name in names(pools)) {
    rows <- pools[[name]]
    s <- units[[rows[1L]]]$settings
    partitions <- split(rows, vapply(units[rows], `[[`, character(1), "partition"))
    ordered <- intersect(c("center", "negative", "positive"), names(partitions))
    categories <- if (strategies[rows[1L]] == "feature_by_category")
      ggchord_body_category_domain(units[rows], s, units[[rows[1L]]]$domain_key, domains)
    partitions <- if (is.null(categories)) partitions[ordered] else
      setNames(lapply(categories$levels, function(cat) partitions[[cat]]), categories$levels)
    pool_half <- max(vapply(units[rows], `[[`, numeric(1), "half"), categories$half %||% 0)
    category_end <- NA_real_
    for (partition in names(partitions)) {
      local <- partitions[[partition]]
      side <- if (is.null(categories)) partition else s$side
      direction <- switch(side, positive = 1, negative = -1, center = 0)
      base <- if (direction > 0) edge[2L] else if (direction < 0) -edge[1L] else 0
      if (direction != 0) {
        base <- base + s$clearance
        if (length(tracks)) {
          reach <- if (direction > 0) tracks[, 2L] else -tracks[, 1L]
          base <- max(base, reach + policy$band_gap)
        }
        if (length(bands)) {
          reach <- vapply(bands, function(x) {
            if (x$scope == name && x$partition != "center") return(-Inf)
            x$center * direction + x$half + if (x$scope == name) s$clearance else policy$band_gap
          }, numeric(1))
          base <- max(base, reach)
        }
      }
      if (is.finite(category_end)) base <- max(base, category_end + s$band_gap)
      capacity <- categories$capacity[[partition]] %||% 1L
      if (length(local)) {
        # Category bands use a common pitch within the trained pool, including
        # categories with zero observations in the current panel.
        placed <- ggchord_body_pack_lanes(units[local], ref, edge, central, tracks, s,
          direction, base, used, capacity, if (is.null(categories)) NULL else pool_half)
        units[local] <- placed
        used <- c(used, placed)
        bands <- c(bands, placed)
        capacity <- max(capacity, vapply(placed, `[[`, integer(1), "lane"))
      }
      if (!is.null(categories)) category_end <- base + 2 * pool_half +
        (capacity - 1) * (2 * pool_half + s$lane_gap)
    }
  }
  for (layer in order) {
    rows <- which(followed & vapply(units, function(x) x$layer == layer, logical(1)))
    for (i in rows) {
      unit <- units[[i]]
      targets <- Filter(function(x) identical(x$layer, unit$settings$layer), units)
      units[[i]] <- ggchord_body_follow(unit, targets, unit$settings, ref, edge, central, tracks)
    }
  }
  units
}

ggchord_prepare_body_positions <- function(plot, cache) {
  interval <- Filter(function(x) identical(x$ggchord_type, "gene_poly"), plot$layers)
  if (!length(interval)) return(NULL)
  ids <- vapply(interval, function(x) x$ggchord_layer_id, character(1))
  interval <- setNames(interval[order(ids)], sort(ids))
  policy <- ggchord_annotation_policy(plot)
  specs <- lapply(interval, function(layer) ggchord_body_strategy(
    layer$ggchord_params$feature_position, layer$ggchord_params$feature_role, policy))
  order <- ggchord_body_dependency_order(specs)
  strategy <- vapply(specs, function(x) x$position$strategy %||% "identity", character(1))
  needs_geometry <- any(strategy != "identity")
  if (is.null(cache$reference)) ggchord_panel_plan(plot, cache)
  frame <- cache$reference
  frame$display_instances <- plot$ggchord$display_instances
  frame$complete_display_instances <- plot$ggchord$complete_display_instances
  frame$complete_reference_ids <- plot$ggchord$complete_reference_ids %||%
    plot$ggchord$data$seq_data$seq_id
  metric <- ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates))
  central <- list(radius_mm = 0, circle_mm = 0, boxes = data.frame())
  if (needs_geometry && isTRUE(frame$circular))
    central <- ggchord_label_center_resources(plot, frame)
  inputs <- lapply(names(interval), function(id) {
    layer <- interval[[id]]
    cache$bodies[[id]]$data
  })
  names(inputs) <- names(interval)
  demands <- if (isTRUE(frame$circular) && any(strategy == "plasmid_inside"))
    ggchord_body_label_demands(plot, inputs, frame, policy) else list()
  result <- Map(function(data, id) {
    if (!NROW(data)) return(list())
    position <- specs[[id]]$position
    strategy <- position$strategy %||% "identity"
    units <- ggchord_body_units(data, id, strategy, frame, metric,
      interval[[id]]$ggchord_params$body_member_rows)
    if (needs_geometry) {
      for (field in names(position$physical))
        ggchord_position_values(position, field, data, frame)
    }
    lapply(units, function(unit) {
      s <- ggchord_body_position_settings(position, unit$data[1L, , drop = FALSE], frame)
      labels <- demands[[id]]
      if (NROW(labels)) unit$labels <- labels[labels$row %in% unit$rows, , drop = FALSE]
      unit$strategy <- strategy
      unit$role <- interval[[id]]$ggchord_params$feature_role
      unit$settings <- s
      unit$domain_key <- if (strategy == "feature_by_category" && s$domain == "plot") {
        settings <- position$settings
        settings$collision_scope <- NULL
        paste(utils::capture.output(dput(list(settings, position$physical))), collapse = "")
      }
      unit$partition <- ggchord_body_partition(unit, strategy, s)
      if (!is.null(unit$data$.pair_side) && !is.na(unit$data$.pair_side[1L]) &&
          unit$data$.pair_side[1L] != 0 && strategy != "feature_by_category") {
        unit$partition <- if (unit$data$.pair_side[1L] > 0) "positive" else "negative"
      }
      explicit_scope <- s$collision_scope
      unit$scope <- if (!is.null(explicit_scope)) paste0("explicit:", explicit_scope) else
        if (policy$scenario == "plasmid" && strategy %in% c("plasmid_inside", "plasmid_outside")) {
          key <- paste(utils::capture.output(dput(list(strategy, s))), collapse = "")
          paste0("plasmid:", key)
        } else paste0("layer:", id)
      unit
    })
  }, inputs, names(inputs))
  units <- do.call(c, unname(result))
  scope <- vapply(units, `[[`, character(1), "scope")
  for (name in unique(scope[startsWith(scope, "explicit:")])) {
    selected <- units[scope == name]
    signatures <- lapply(selected, function(unit) list(unit$strategy,
      specs[[unit$layer]]$position$settings, specs[[unit$layer]]$position$physical))
    if (length(unique(signatures)) != 1L)
      ggchord_stop("Incompatible Position requests in collision_scope '",
        sub("explicit:", "", name, fixed = TRUE), "'")
  }
  list(units = units, inputs = inputs, specs = specs, needs_geometry = needs_geometry,
    frame = frame, policy = policy, order = order, metric = metric, central = central)
}

ggchord_learn_position_domains <- function(preparations) {
  units <- unlist(lapply(preparations, `[[`, "units"), recursive = FALSE)
  units <- Filter(function(x) !is.null(x$domain_key), units)
  if (!length(units)) return(list())
  groups <- split(units, vapply(units, `[[`, character(1), "domain_key"))
  lapply(groups, function(group) {
    observed <- sort(unique(vapply(group, `[[`, character(1), "category")),
      na.last = NA, method = "radix")
    factors <- Filter(length, lapply(group, function(x) levels(x$data$position_group)))
    declared <- group[[1L]]$settings$levels
    if (is.null(declared) && length(factors)) {
      declared <- unique(unlist(factors, use.names = FALSE))
      # Shared factor orders must agree on every pair they have in common.
      compatible <- vapply(factors, function(x) identical(x, declared[declared %in% x]), logical(1))
      if (!all(compatible)) ggchord_body_error(group[[1L]],
        "plot-domain category factors have incompatible level order; supply levels")
    }
    list(levels = declared %||% observed, observed = observed, capacity = list(),
      half = max(vapply(group, `[[`, numeric(1), "half")))
  })
}

ggchord_position_domain_capacity <- function(domains, plans) {
  units <- unlist(lapply(plans, `[[`, "units"), recursive = FALSE)
  for (unit in units) {
    key <- unit$domain_key
    if (is.null(key)) next
    partition <- unit$partition
    sizes <- domains[[key]]$capacity
    sizes[[partition]] <- max(sizes[[partition]] %||% 1L, unit$lane)
    domains[[key]]$capacity <- sizes
  }
  domains
}

ggchord_body_shared_resources <- function(prepared, contexts, backbone) {
  frame <- prepared$frame
  resources <- lapply(frame$seqs, function(id) {
    local <- contexts[[id]]
    metric <- prepared$metric
    # The same local frame places the quantitative band and its obstacle.
    # Keep the envelope for a backbone without treating its centreline as
    # another occupied body (its own neutral features may coincide with it).
    spans <- matrix(c(-backbone$negative[[id]], backbone$positive[[id]]), nrow = 1L)
    track <- local$tracks
    if (NROW(track)) spans <- rbind(spans, track)
    resource <- if (NROW(track)) c("reference", rep("track", nrow(track))) else "reference"
    lens <- frame$sequence_reference$lens[[id]]
    path <- seq(0, lens, length.out = if (isTRUE(frame$collinear) &&
      !isTRUE(frame$curved_backbone)) 2L else 129L)
    lapply(seq_len(nrow(spans)), function(row) {
      span <- spans[row, ] * metric
      low <- ggchord_track_point(path, id, span[1L], 0, frame)
      high <- ggchord_track_point(rev(path), id, span[2L], 0, frame)
      list(sid = id, type = resource[row], part = list(xy = rbind(low, high),
        closed = TRUE, stroke = 0))
    })
  })
  unlist(resources, recursive = FALSE)
}

ggchord_body_shared_projection <- function(plot, frame, units, contours, resources) {
  if (!isTRUE(frame$collinear)) return(frame)
  bend <- function(part, id) {
    d <- data.frame(x = part$xy[, 1L], y = part$xy[, 2L], seq_id = unname(id))
    if (isTRUE(frame$curved_backbone)) {
      d <- ggchord_bend_subdivide(d, frame$sequence_reference, part$closed)
      d$y <- d$y + ggchord_backbone_bend(d$x, id, frame$sequence_reference)
    }
    d
  }
  if (isTRUE(plot$coordinates$ggchord_radial)) {
    # The projection's automatic central radius depends on the visible
    # bodies and fixed bands, so supply the candidate geometry before
    # comparing references in the same display-space frame.
    by_owner <- split(seq_along(units), vapply(units, `[[`, character(1), "layer"))
    frame$layer_geometry <- lapply(by_owner, function(rows) {
      data <- lapply(rows, function(i) ggchord_rbind_fill(lapply(contours[[i]],
        bend, id = units[[i]]$sid)))
      list(gene_poly = ggchord_rbind_fill(data) %||% data.frame())
    })
    bands <- Filter(function(x) x$type == "track", resources)
    if (length(bands)) frame$track_obstacles <- ggchord_rbind_fill(lapply(bands, function(band) {
      id <- band$sid
      normal <- band$part$xy[, 2L] - frame$sequence_reference$y[[id]]
      data.frame(seq_id = id, start = 1L, end = frame$sequence_reference$lens[[id]],
        normal_min = min(normal), normal_max = max(normal))
    }))
    frame$ribbon_clearance <- ggchord_backbone_clearance(plot, frame$seqs)
    frame <- ggchord_radial_paths(frame, plot)$reference
  } else if (isTRUE(plot$coordinates$ggchord_sankey)) {
    frame <- ggchord_sankey_paths(frame, plot)$reference
  } else if (identical(plot$coordinates$collinear_seq_axis, "vertical")) {
    frame <- ggchord_project_vertical_layout(frame)
  }
  frame
}

ggchord_body_shared_conflict <- function(plot, units, prepared, contexts, resources) {
  sid <- vapply(units, `[[`, character(1), "sid")
  strategy <- vapply(units, `[[`, character(1), "strategy")
  wants_clear <- strategy %in% c(ggchord_body_allocators, "feature_follow")
  protected <- vapply(units, function(x) !identical(x$role, "region"), logical(1))
  explicit_limits <- c(plot$coordinates$user_xlim, plot$coordinates$user_ylim)
  has_tracks <- any(vapply(resources, function(x) x$type == "track", logical(1)))
  if (!any(wants_clear) && !length(explicit_limits) && !has_tracks) return(NULL)
  contours <- if (isTRUE(plot$coordinates$ggchord_radial)) lapply(seq_along(units), function(i)
    ggchord_body_native_contours(units[[i]], units[[i]]$center, contexts[[sid[i]]]$ref))
  frame <- ggchord_body_shared_projection(plot, prepared$frame, units, contours, resources)
  scale <- ggchord_annotation_metric(frame)
  project <- function(xy, id, closed) {
    if (isTRUE(frame$curved_backbone)) {
      d <- ggchord_bend_subdivide(data.frame(x = xy[, 1L], y = xy[, 2L], seq_id = unname(id)),
        frame$sequence_reference, closed)
      xy <- as.matrix(d[c("x", "y")])
    }
    ggchord_project_position_points(xy, unname(id), frame)
  }
  footprint <- function(parts, id) {
    unlist(lapply(parts, function(part)
      ggchord_body_footprint(list(part), scale, function(xy) project(xy, id, part$closed))),
      recursive = FALSE)
  }
  unchanged_projection <- !any(vapply(c("curved_backbone", "radial_projected",
    "sankey_projected", "vertical_projected"), function(field) isTRUE(frame[[field]]), logical(1)))
  placements <- lapply(seq_along(units), function(i) {
    unit <- units[[i]]
    ref <- contexts[[sid[i]]]$ref
    if (unchanged_projection && !is.null(unit$footprint) &&
        identical(unname(ref$units), unname(scale))) return(unit$footprint)
    parts <- if (!is.null(contours)) contours[[i]] else
      ggchord_body_native_contours(unit, unit$center, ref)
    footprint(parts, sid[i])
  })
  reserved <- lapply(resources, function(x) footprint(list(x$part), x$sid))
  bounds <- function(parts) attr(parts, "bbox", exact = TRUE) %||%
    ggchord_body_footprint_bbox(parts)
  extents <- t(vapply(placements, bounds, numeric(4L)))
  fixed <- if (length(reserved)) t(vapply(reserved, bounds, numeric(4L))) else
    matrix(numeric(), ncol = 4L)
  index <- ggchord_bounds_index(extents[, 1L], extents[, 2L], extents[, 3L], extents[, 4L])
  hits <- function(box, boxes, index = NULL) {
    rows <- if (!is.null(index) && all(is.finite(box)))
      sort(ggchord_bounds_neighbours(index, box[1:2], box[3:4])) else seq_len(nrow(boxes))
    rows[which(box[1L] < boxes[rows, 2L] - 1e-8 & box[2L] > boxes[rows, 1L] + 1e-8 &
      box[3L] < boxes[rows, 4L] - 1e-8 & box[4L] > boxes[rows, 3L] + 1e-8)]
  }
  indices <- setNames(seq_along(units), vapply(units, `[[`, character(1), "id"))
  roots <- vapply(seq_along(units), function(i) {
    while (!is.null(units[[i]]$anchor_unit_id)) i <- indices[[units[[i]]$anchor_unit_id]]
    i
  }, integer(1L))
  viewport <- c(range(plot$coordinates$user_xlim %||% c(-Inf, Inf)),
    range(plot$coordinates$user_ylim %||% c(-Inf, Inf))) / rep(scale, each = 2L)
  for (i in which(protected)) {
    box <- extents[i, ]
    body <- units[[i]]
    if (body$strategy != "identity" && (box[1L] < viewport[1L] - 1e-8 ||
        box[2L] > viewport[2L] + 1e-8 || box[3L] < viewport[3L] - 1e-8 ||
        box[4L] > viewport[4L] + 1e-8))
      return(list(rows = i, roots = roots[i], obstacle = "fixed canvas boundary"))
    collisions <- hits(box, fixed)
    for (j in collisions) {
      obstacle <- resources[[j]]
      if (sid[i] == obstacle$sid || (!wants_clear[i] && obstacle$type != "track")) next
      if (ggchord_body_footprints_overlap(placements[[i]], reserved[[j]]))
        return(list(rows = i, roots = roots[i],
          obstacle = paste(obstacle$type, "on reference instance", obstacle$sid)))
    }
    for (j in hits(box, extents, index)) {
      if (j <= i || !protected[j] || roots[i] == roots[j] ||
          !(wants_clear[i] || wants_clear[j])) next
      # Local lane policies define deliberate overlap inside the same
      # reference, including same-type category overlays. Followers need
      # joint validation against any body outside their own related parts.
      if (sid[i] == sid[j] && !any(strategy[c(i, j)] == "feature_follow")) next
      if (!ggchord_body_footprints_overlap(placements[[i]], placements[[j]])) next
      return(list(rows = c(i, j), roots = unique(roots[c(i, j)]),
        obstacle = paste0("body in layer '", units[[j]]$layer, "', unit '", units[[j]]$id, "'")))
    }
  }
  NULL
}

ggchord_allocate_shared_bodies <- function(plot, prepared, contexts, backbone, domains) {
  units <- prepared$units
  refs <- vapply(units, `[[`, character(1), "sid")
  multiple <- length(prepared$frame$seqs) > 1L
  resources <- if (multiple) ggchord_body_shared_resources(prepared, contexts, backbone) else list()
  # Local lane decisions depend only on floors within their own reference.
  # A shared-collision retry on one reference need not repack all the others.
  by_reference <- split(seq_along(refs), factor(refs, levels = unique(refs)))
  local_plans <- new.env(parent = emptyenv())
  solve <- function(floors) {
    planned <- units
    for (id in names(by_reference)) {
      rows <- by_reference[[id]]
      local_floors <- floors[rows]
      previous <- local_plans[[id]]
      if (!is.null(previous) && identical(previous$floors, local_floors)) {
        planned[rows] <- previous$units
        next
      }
      local <- contexts[[id]]
      for (i in rows) planned[[i]]$lane_floor <- floors[i]
      result <- ggchord_body_allocate_reference(planned[rows], local$ref,
        local$edge, prepared$central, local$tracks, prepared$policy, prepared$order, domains)
      local_plans[[id]] <- list(floors = local_floors, units = result)
      planned[rows] <- result
    }
    planned
  }
  floors <- rep(1L, length(units))
  initial <- solve(floors)
  needs_check <- multiple ||
    any(vapply(units, function(x) x$strategy == "feature_follow", logical(1))) ||
    length(c(plot$coordinates$user_xlim, plot$coordinates$user_ylim)) > 0L
  if (!needs_check) return(initial)
  collision <- ggchord_body_shared_conflict(plot, initial, prepared, contexts, resources)
  if (is.null(collision)) return(initial)
  first <- collision
  options <- function(floors, current, collision) {
    indices <- collision$roots
    movable <- vapply(current[indices], function(x) is.na(x$pin) &&
      x$strategy %in% ggchord_body_allocators && x$lane < x$settings$max_lanes,
      logical(1))
    indices <- indices[movable]
    # Retain earlier stable source requests or greater declared priority.
    priority <- vapply(current[indices], function(x)
      if (x$settings$order == "priority") x$priority else 0, numeric(1))
    ranked <- order(priority, -vapply(current[indices], `[[`, numeric(1), "start"),
      vapply(current[indices], `[[`, character(1), "id"), method = "radix")
    lapply(indices[ranked], function(i) {
      next_ <- floors
      next_[i] <- current[[i]]$lane + 1L
      next_
    })
  }
  queue <- options(floors, initial, collision)
  visited <- new.env(hash = TRUE, parent = emptyenv())
  limit <- 48L
  tries <- 0L
  while (length(queue) && tries < limit) {
    proposal <- queue[[1L]]
    queue <- queue[-1L]
    key <- paste(proposal, collapse = ",")
    if (exists(key, envir = visited, inherits = FALSE)) next
    visited[[key]] <- TRUE
    tries <- tries + 1L
    result <- tryCatch(solve(proposal), ggchord_body_position_error = function(e) NULL)
    if (is.null(result)) next
    conflict <- ggchord_body_shared_conflict(plot, result, prepared, contexts, resources)
    if (is.null(conflict)) return(result)
    queue <- c(queue, options(proposal, result, conflict))
  }
  unit <- initial[[first$rows[1L]]]
  owner <- vapply(initial[first$rows], `[[`, character(1), "layer")
  ids <- vapply(initial[first$rows], `[[`, character(1), "id")
  reason <- if (length(queue)) "search_budget" else "shared_constraints"
  ggchord_abort(paste0("Layer '", unit$layer, "', placement unit '", unit$id,
    "' collides with ", first$obstacle, ". ",
    if (reason == "search_budget") "No solution found within the shared body search budget." else
      "Available lanes or fixed positions do not allow collision-free placement."),
    class = "ggchord_body_position_error", owner_layer = owner, placement_unit_id = ids,
    reason_code = reason, call = NULL)
}

ggchord_resolve_body_positions <- function(plot, prepared, domains) {
  if (is.null(prepared)) return(NULL)
  units <- prepared$units
  frame <- prepared$frame
  metric <- prepared$metric
  central <- prepared$central
  if (prepared$needs_geometry && length(units)) {
    sid <- vapply(units, `[[`, character(1), "sid")
    visible <- frame$backbone_bounds
    backbone_edge <- ggchord_backbone_clearance(plot, frame$seqs)
    angular <- isTRUE(frame$circular)
    axis_floor <- if (angular) ggchord_circular_axis_inner_limit(
      setNames(visible$inner, visible$seq_id), frame$axis_ticks, plot, metric)
    contexts <- lapply(frame$seqs, function(key) {
      at <- which(sid == key)
      ref <- ggchord_body_reference(frame, key, metric, ggchord_path_normal_axis(plot$coordinates))
      ref$xlim <- plot$coordinates$user_xlim
      ref$ylim <- plot$coordinates$user_ylim
      if (any(strategies <- vapply(units[at], function(unit) !is.null(unit$settings$body_region), logical(1))) &&
          !ref$circle)
        ggchord_body_error(units[[at[which(strategies)[1L]]]],
          "plasmid positions require a circular reference path")
      edge <- if (angular) {
        row <- visible[match(key, visible$seq_id), , drop = FALSE]
        unname(c((min(row$inner, axis_floor[[key]]) - row$center) / metric,
          (row$outer - row$center) / metric))
      } else unname(c(-backbone_edge$negative[[key]], backbone_edge$positive[[key]]))
      pair <- frame$pair_paths[[key]]
      if (!is.null(pair)) {
        edge <- c(min(edge[1L], min(pair$extent)), max(edge[2L], max(pair$extent)))
      }
      tracks <- ggchord_body_track_bounds(plot, key, frame, metric, central$radius_mm)
      list(ref = ref, edge = edge, tracks = tracks)
    })
    names(contexts) <- frame$seqs
    units <- ggchord_allocate_shared_bodies(plot, prepared, contexts, backbone_edge, domains)
  } else {
    units <- lapply(units, function(unit) {
      pair_off <- if (!is.null(unit$data$.pair_offset_mm)) unit$data$.pair_offset_mm[1L] else 0
      unit$center <- if (is.na(pair_off)) 0 else pair_off
      unit$lane <- NA_integer_
      unit$region <- "backbone"
      unit
    })
  }
  placed <- lapply(prepared$inputs, function(data) {
    if (!NROW(data)) return(NULL)
    data.frame(.position_name = rep(NA_character_, nrow(data)),
      .position_lane = rep(NA_integer_, nrow(data)),
      .placement_unit_id = rep(NA_character_, nrow(data)),
      .body_region = rep(NA_character_, nrow(data)),
      .normal_offset = rep(NA_real_, nrow(data)))
  })
  for (unit in units) {
    layer <- unit$layer
    placed[[layer]][unit$rows, ] <- list(unit$strategy, unit$lane, unit$id,
      unit$region, unit$center * metric)
  }
  plan <- list(rows = placed, units = units, specs = prepared$specs, metric = metric)
  if (any(vapply(units, function(u) identical(u$strategy, "plasmid_inside"), logical(1)))) {
    plan$prepared <- prepared
    plan$domains <- domains
  }
  plan
}

ggchord_plan_body_positions <- function(plot, cache) {
  prepared <- ggchord_prepare_body_positions(plot, cache)
  domains <- ggchord_learn_position_domains(list(prepared))
  plan <- ggchord_resolve_body_positions(plot, prepared, domains)
  if (length(domains) && length(unique(vapply(plan$units, `[[`, character(1), "sid"))) > 1L) {
    domains <- ggchord_position_domain_capacity(domains, list(plan))
    plan <- ggchord_resolve_body_positions(plot, prepared, domains)
  }
  plan
}

# Retry one occupied annulus at a time. Translate the remaining inward
# lanes together so widening this gap preserves their mutual clearances.
ggchord_retry_plasmid_gaps <- function(plot, plan, layout, geometry_cache, gap_cache = NULL) {
  placed_ids <- function(layout) {
    positions <- layout$annotation_positions
    positions$request_id[positions$status %in% c("placed", "overlap_allowed")]
  }
  crossings <- function(layout) sum(vapply(layout$layer_geometry, function(group) {
    d <- group$domain_label
    length(unique(d$request_id[d$.component == "leader" & d$.leader_crosses_text %in% TRUE]))
  }, integer(1)))
  retained <- placed_ids(layout)
  text_crossings <- crossings(layout)
  tried <- character()
  repeat {
    feedback <- layout$plasmid_gap_feedback
    units <- plan$units
    unit_ids <- vapply(units, `[[`, character(1), "id")
    inward <- vapply(units, function(u) identical(u$strategy, "plasmid_inside"), logical(1))
    centers <- vapply(units, `[[`, numeric(1), "center")
    refs <- vapply(units, `[[`, character(1), "sid")
    owners <- match(feedback$placement_unit_id, unit_ids)
    pending <- which(!is.na(owners) & !feedback$placement_unit_id %in% tried)
    if (!length(pending)) return(layout)
    owner <- owners[pending[1L]]
    same <- inward & refs == refs[owner]
    boundary <- same & centers == centers[owner]
    deeper <- same & centers < centers[owner]
    tried <- c(tried, unit_ids[boundary])
    if (!any(deeper)) next
    rows <- feedback$placement_unit_id %in% unit_ids[boundary]
    pitch <- max(.5, feedback$height_mm[rows])
    # A drawable but obstructed cluster may borrow one extra row per
    # affected leader. Actual placement failures can use all legal room.
    crossing_budget <- if (all(feedback$crossed[rows])) sum(feedback$height_mm[rows]) else Inf

    # Reuse materialised inputs and trained facet domains. Fixed resources,
    # followers and neighbouring pools are resolved by the usual body solver.
    prepared <- plan$prepared
    for (i in which(inward)) prepared$units[[i]]$pin <- units[[i]]$lane
    widen <- function(distance) {
      for (i in which(inward))
        prepared$units[[i]]$retry_center <- centers[i] - if (deeper[i]) distance else 0
      tryCatch(ggchord_resolve_body_positions(plot, prepared, plan$domains),
        ggchord_body_position_error = function(e) NULL)
    }
    distance <- 0
    repeat {
      next_distance <- distance + pitch
      candidate <- widen(next_distance)
      limited <- is.null(candidate)
      if (limited) {
        # A full text row can exceed the remaining physical room. Test the
        # last legal fraction before giving this annulus an overflow result.
        lo <- distance
        hi <- next_distance
        while (hi - lo > .05) {
          mid <- (lo + hi) / 2
          partial <- widen(mid)
          if (is.null(partial)) hi <- mid else {
            lo <- mid
            candidate <- partial
          }
        }
      }
      if (is.null(candidate)) break
      # The reference and prepared bodies have not changed. Reuse this
      # panel's cache and regenerate only layers whose positions changed.
      trial <- ggchord_geometry_with_body_plan(plot, candidate, geometry_cache, gap_cache)
      visible <- placed_ids(trial)
      trial_crossings <- crossings(trial)
      gained <- length(visible) > length(retained) || trial_crossings < text_crossings
      if (gained && all(retained %in% visible)) {
        plan <- candidate
        layout <- trial
        retained <- visible
        text_crossings <- trial_crossings
        tried <- character()
        break
      }
      if (limited || next_distance >= crossing_budget) break
      distance <- next_distance
    }
  }
}

ggchord_attach_body_positions <- function(geometry, plan, layer) {
  rows <- plan$rows[[layer]]
  if (!NROW(geometry) || !NROW(rows) || is.null(geometry$source_row)) return(geometry)
  geometry[c(".body_region", ".placement_unit_id", ".position_lane", ".normal_offset")] <-
    rows[geometry$source_row, c(".body_region", ".placement_unit_id",
      ".position_lane", ".normal_offset"), drop = FALSE]
  geometry
}

ggchord_body_position_records <- function(plan, layout) {
  units <- plan$units
  n <- length(units)
  if (!n) return(NULL)
  lens_map <- layout$sequence_reference$lens
  sids <- vapply(units, `[[`, character(1L), "sid")
  centers <- vapply(units, `[[`, numeric(1L), "center")
  anchors <- numeric(n)
  is_cont <- ggchord_is_continuous_unit(layout$seq_unit %||% layout$sequence_reference$seq_unit)
  for (i in seq_len(n)) {
    unit <- units[[i]]
    coords <- unit$data
    anchors[i] <- ggchord_feature_label_position(coords[1L, , drop = FALSE],
      unname(lens_map[sids[i]]), "middle", coords$strand[1L], continuous = is_cont)$along
  }
  # Batch backbone frame queries per display instance/reference within this
  # layout snapshot rather than querying once per placement unit.
  points <- matrix(NA_real_, nrow = n, ncol = 2L)
  groups <- split(seq_len(n), sids)
  metric <- plan$metric
  for (sid in names(groups)) {
    idx <- groups[[sid]]
    frame <- ggchord_panel_backbone_frame(layout, sid, anchors[idx])
    scale <- centers[idx] * metric
    points[idx, 1L] <- frame$xy[, 1L] + frame$normal[, 1L] * scale
    points[idx, 2L] <- frame$xy[, 2L] + frame$normal[, 2L] * scale
  }
  rows <- lapply(seq_len(n), function(i) {
    unit <- units[[i]]
    spec <- plan$specs[[unit$layer]]
    declaration <- if (spec$origin == "explicit") unit$strategy else NA_character_
    point <- as.numeric(points[i, ])
    list(owner_layer = unit$layer, entity_id = paste(unit$entity, collapse = ", "),
      placement_unit_id = unit$id, reference_id = unit$source,
      display_instance = unit$instance, declared_position = declaration,
      resolved_position = unit$strategy, default_origin = spec$origin,
      resolved_position_settings = unit$settings, position_priority = unit$priority,
      body_region = unit$region, partition = unit$partition, position_lane = unit$lane,
      position_frame = unit$frame, normal_offset_mm = unit$center, tangent_offset_mm = 0,
      anchor_owner = unit$anchor_owner %||% NA_character_,
      status = "placed", reason_code = NA_character_,
      source_anchor = list(seq_id = unit$source, intervals = unit$source_bounds),
      source_members = unit$members, display_anchor = setNames(point, c("x", "y")))
  })
  fields <- names(rows[[1L]])
  nested <- c("resolved_position_settings", "source_anchor", "source_members", "display_anchor")
  columns <- lapply(fields, function(field) {
    values <- unname(lapply(rows, `[[`, field))
    if (field %in% nested) I(values) else unlist(values, use.names = FALSE)
  })
  list2DF(setNames(columns, fields))
}
