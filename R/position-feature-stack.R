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
    reach <- tapply(tick_radius[at] - (element@linewidth %||% 0) * units_per_mm / 2,
      ticks$accver[at], min)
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
    depth[idx[movable]] <- pmax(inner[movable], edge[text$accver[idx[movable]]] -
      .85 * units_per_mm - (outer[movable] - inner[movable]))
  }
  reach <- tapply(depth[is.finite(depth) & depth > 0],
    text$accver[is.finite(depth) & depth > 0], min)
  limit[names(reach)] <- pmin(limit[names(reach)], reach)
  limit
}


ggchord_body_allocators <- c("feature_avoid_overlap", "feature_by_category",
  "feature_by_strand", "plasmid_inside", "plasmid_outside", "transcript_lanes")

ggchord_body_controls <- function(strategy) {
  c("position_unit", "position_priority",
    if (strategy %in% c(ggchord_body_allocators, "feature_offset", "feature_follow")) "position_offset",
    if (strategy %in% c(ggchord_body_allocators, "feature_manual_lanes")) "position_lane",
    if (strategy == "feature_by_category") "position_category",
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

ggchord_body_units <- function(data, layer, strategy, layout, metric) {
  caller <- paste0("Layer '", layer, "' position_", strategy)
  ggchord_validate_position_controls(data, ggchord_body_controls(strategy), caller)
  ref <- ggchord_position_references(layout, data$accver)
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
  key <- ggchord_annotation_key(layer, data$accver, ref$instance, unit_id)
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
      (data$.biological_source_row %||% identity$source_row)[rows])
    list(id = key[i], entity = unique(ifelse(is.na(identity$id[rows]),
        identity$key[rows], identity$id[rows])),
      canonical = unique(identity$key[rows]), ambiguous = any(identity$ambiguous[rows]),
      start = min(start), end = max(end), data = data[rows, , drop = FALSE],
      rows = rows, members = unique(unlist(members, use.names = FALSE)),
      layer = layer, sid = as.character(data$accver[i]), source = ref$source[i],
      instance = ref$instance[i], source_bounds = data.frame(start = start, end = end,
        strand = strand), strand = unique(strand),
      half = max(data$.feature_clearance_width[rows] %||% 0) / (2 * metric),
      pin = as.integer(control("position_lane", NA_integer_)),
      category = as.character(control("position_category", NA_character_)),
      priority = control("position_priority", 0), frame = frame,
      shift = control("position_offset", NA_real_))
  })
}

ggchord_body_partition <- function(unit, strategy, settings) {
  if (strategy == "reading_frames") return(if (unit$frame > 0) "positive" else "negative")
  if (strategy == "feature_by_category") {
    if (is.na(unit$category) || !nzchar(unit$category))
      ggchord_stop("Layer '", unit$layer, "': missing position_category for unit ", unit$id)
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
  data <- unit$data
  n <- nrow(data)
  len <- ref$length
  period <- ref$periodic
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
      } else if (nrow(xy) > 1L && min(xy[, 1L]) == 1 &&
          max(xy[, 2L]) == len && (isTRUE(data$origin_spanning[i]) ||
            isTRUE(data$cross_origin[i]) || isTRUE(data$crosses_origin[i]) ||
            ggchord_segments_cross_seam(data$segments[[i]], len))) {
        old <- xy[, 1L] < len / 2
        xy[old, ] <- xy[old, , drop = FALSE] + len
      }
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
  if (!period) return(xy)
  do.call(rbind, lapply(seq_len(nrow(xy)), function(i) {
    width <- diff(xy[i, ])
    if (width >= len) return(matrix(c(0, len), nrow = 1))
    start <- xy[i, 1L] %% len
    finish <- start + width
    if (finish > len) rbind(c(start, len), c(0, finish - len)) else
      matrix(c(start, finish), nrow = 1)
  }))
}

ggchord_body_reference <- function(layout, sid, metric) {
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
  any(outer(parts[, 1L], other[, 2L], "<=") & outer(parts[, 2L], other[, 1L], ">="))
}

ggchord_body_error <- function(unit, message) {
  ggchord_stop("Layer '", unit$layer, "', placement unit '", unit$id, "': ", message)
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
      radius <- layout$backbone_bounds$center[match(sid, layout$backbone_bounds$accver)] / metric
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
    direction, band, occupied, category_capacity = NULL, category_width = NULL) {
  overlap <- settings$overlap %||% "separate"
  pins <- vapply(units, `[[`, integer(1), "pin")
  hard <- which(!is.na(pins))
  if (length(hard) && any(pins[hard] > settings$max_lanes))
    ggchord_body_error(units[[hard[which(pins[hard] > settings$max_lanes)[1L]]]], "pinned lane exceeds max_lanes")
  width <- max(vapply(units, `[[`, numeric(1), "half"), category_width %||% 0)
  pitch <- 2 * width + settings$lane_gap
  if (pitch <= 0) pitch <- 1e-6
  region <- settings$body_region %||% "unconstrained"
  occupied_here <- list()
  order <- ggchord_body_order(units, settings$order == "priority")
  order <- c(intersect(order, hard), setdiff(order, hard))
  limit <- max(length(units) + 1L, pins[hard] + length(units) + 1L, category_capacity %||% 0)
  # Keep gaps left by pinned lanes without materializing all empty slots.
  budget <- min(settings$max_lanes, limit)
  for (i in order) {
    unit <- units[[i]]
    shift <- if (is.na(unit$shift)) 0 else unit$shift
    preferred <- if (!is.na(pins[i])) pins[i] else NA_integer_
    lane <- if (is.na(preferred)) 1 else preferred
    side <- direction
    repeat {
      if (lane > budget) ggchord_body_error(unit,
        "no collision-free physical lane within max_lanes or the available space")
      if (direction == 0) {
        index <- ceiling((lane - 1) / 2) * if (lane %% 2L) -1 else 1
        center <- index * pitch + shift
      } else {
        center <- direction * (band + width + (lane - 1) * pitch) + shift
      }
      fixed <- tracks
      legal <- ggchord_body_fit(unit, center, ref, edge, central, fixed, region,
        settings$clearance, side)
      if (legal && length(occupied)) {
        legal <- !any(vapply(occupied, function(other) {
          if (unit$half + other$half <= abs(center - other$center) + 1e-8) return(FALSE)
          parts <- ggchord_body_parts(unit, ref, "geometry", center, 0, ref$metric)
          ggchord_body_overlap(parts, other$actual_parts)
        }, logical(1)))
      }
      parts <- if (legal) ggchord_body_parts(unit, ref, settings$collision,
        center, settings$padding, ref$metric) else NULL
      collision <- if (!legal || overlap == "keep") FALSE else any(vapply(
        occupied_here, function(other) {
          if (identical(settings$compact, FALSE) && lane == other$lane) return(TRUE)
          if (lane != other$lane && abs(center - other$center) >=
              unit$half + other$half + settings$lane_gap - 1e-8) return(FALSE)
          ggchord_body_overlap(parts, other$parts)
        }, logical(1)))
      if (legal && !collision) break
      if (!is.na(preferred)) ggchord_body_error(unit, "pinned lane conflicts with a body or hard boundary")
      if (direction < 0 && ref$circle && center - unit$half + ref$radius <= central$circle_mm)
        ggchord_body_error(unit, "body cannot fit inside the available circular region")
      lane <- lane + 1
    }
    unit$lane <- as.integer(lane)
    unit$center <- center
    unit$parts <- parts
    unit$actual_parts <- ggchord_body_parts(unit, ref, "geometry", center, 0, ref$metric)
    unit$region <- region
    units[[i]] <- unit
    occupied_here[[length(occupied_here) + 1L]] <- unit
  }
  units
}

ggchord_body_category_domain <- function(units, settings, domain_key, domains) {
  observed <- vapply(units, `[[`, character(1), "category")
  trained <- if (settings$domain == "plot") domains[[domain_key]]
  factors <- unique(unlist(lapply(units, function(x) levels(x$data$position_category)),
    use.names = FALSE))
  levels <- settings$levels %||% trained$levels %||% if (length(factors)) factors else
    sort(unique(observed), method = "radix")
  if (length(setdiff(observed, levels))) ggchord_body_error(units[[1L]],
    paste("unknown position_category:", paste(setdiff(observed, levels), collapse = ", ")))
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
    unit$center <- 0
    unit$region <- if (strategy == "identity") "backbone" else "unconstrained"
    if (strategy == "feature_offset") unit$center <- if (is.na(unit$shift)) s$offset else unit$shift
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
        placed <- ggchord_body_allocate(units[local], ref, edge, central, tracks, s,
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
  backbone <- Filter(function(x) identical(x$ggchord_type, "seq"), plot$layers)
  policy <- ggchord_annotation_policy(plot)
  specs <- lapply(interval, function(layer) ggchord_body_strategy(
    layer$ggchord_params$feature_position, layer$ggchord_params$feature_role, policy))
  order <- ggchord_body_dependency_order(specs)
  strategy <- vapply(specs, function(x) x$position$strategy %||% "identity", character(1))
  needs_geometry <- any(strategy != "identity")
  sub <- plot
  sub$layers <- backbone
  frame <- if (needs_geometry) compute_chord_geometry_single(sub, cache) else list()
  frame$display_instances <- plot$ggchord$display_instances
  frame$complete_display_instances <- plot$ggchord$complete_display_instances
  frame$complete_reference_ids <- plot$ggchord$complete_reference_ids %||%
    plot$ggchord$data$seq_data$accver
  metric <- ggchord_units_per_mm(ggchord_path_normal_axis(plot$coordinates))
  central <- list(radius_mm = 0, circle_mm = 0, boxes = data.frame())
  if (needs_geometry && isTRUE(frame$circular))
    central <- ggchord_label_center_resources(plot, frame)
  inputs <- lapply(names(interval), function(id) {
    layer <- interval[[id]]
    if (needs_geometry) {
      sub$layers <- c(backbone, list(layer))
      compute_chord_geometry_single(sub, cache, body_measure = TRUE)
    } else ggchord_resolve_layer_input(layer, ggchord_layer_fallback(layer, plot$ggchord$data))
  })
  names(inputs) <- names(interval)
  result <- Map(function(data, id) {
    if (!NROW(data)) return(list())
    position <- specs[[id]]$position
    strategy <- position$strategy %||% "identity"
    units <- ggchord_body_units(data, id, strategy, frame, metric)
    if (needs_geometry) {
      for (field in names(position$physical))
        ggchord_position_values(position, field, data, frame)
    }
    lapply(units, function(unit) {
      s <- ggchord_body_position_settings(position, unit$data[1L, , drop = FALSE], frame)
      unit$strategy <- strategy
      unit$role <- interval[[id]]$ggchord_params$feature_role
      unit$settings <- s
      unit$domain_key <- if (strategy == "feature_by_category" && s$domain == "plot") {
        settings <- position$settings
        settings$collision_scope <- NULL
        paste(capture.output(dput(list(settings, position$physical))), collapse = "")
      }
      unit$partition <- ggchord_body_partition(unit, strategy, s)
      explicit_scope <- s$collision_scope
      unit$scope <- if (!is.null(explicit_scope)) paste0("explicit:", explicit_scope) else
        if (policy$scenario == "plasmid" && strategy %in% c("plasmid_inside", "plasmid_outside")) {
          key <- paste(capture.output(dput(list(strategy, s))), collapse = "")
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
    factors <- Filter(length, lapply(group, function(x) levels(x$data$position_category)))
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

ggchord_resolve_body_positions <- function(plot, prepared, domains) {
  if (is.null(prepared)) return(NULL)
  units <- prepared$units
  frame <- prepared$frame
  metric <- prepared$metric
  central <- prepared$central
  policy <- prepared$policy
  if (prepared$needs_geometry && length(units)) {
    sid <- vapply(units, `[[`, character(1), "sid")
    visible <- frame$backbone_bounds
    backbone_edge <- ggchord_backbone_clearance(plot, frame$seqs)
    angular <- isTRUE(frame$circular)
    axis_floor <- if (angular) ggchord_circular_axis_inner_limit(
      setNames(visible$inner, visible$accver), frame$axis_ticks, plot, metric)
    for (key in unique(sid)) {
      at <- which(sid == key)
      ref <- ggchord_body_reference(frame, key, metric)
      ref$xlim <- plot$coordinates$user_xlim
      ref$ylim <- plot$coordinates$user_ylim
      if (any(strategies <- vapply(units[at], function(unit) !is.null(unit$settings$body_region), logical(1))) &&
          !ref$circle)
        ggchord_body_error(units[[at[which(strategies)[1L]]]],
          "plasmid positions require a circular reference path")
      edge <- if (angular) {
        row <- visible[match(key, visible$accver), , drop = FALSE]
        unname(c((min(row$inner, axis_floor[[key]]) - row$center) / metric,
          (row$outer - row$center) / metric))
      } else unname(c(-backbone_edge$negative[[key]], backbone_edge$positive[[key]]))
      tracks <- ggchord_body_track_bounds(plot, key, frame, metric, central$radius_mm)
      units[at] <- ggchord_body_allocate_reference(units[at], ref, edge, central, tracks,
        policy, prepared$order, domains)
    }
  } else {
    units <- lapply(units, function(unit) {
      unit$center <- 0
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
  list(rows = placed, units = units, specs = prepared$specs, metric = metric)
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

ggchord_attach_body_positions <- function(geometry, plan, layer) {
  rows <- plan$rows[[layer]]
  if (!NROW(geometry) || !NROW(rows) || is.null(geometry$source_row)) return(geometry)
  geometry[c(".body_region", ".placement_unit_id", ".position_lane", ".normal_offset")] <-
    rows[geometry$source_row, c(".body_region", ".placement_unit_id",
      ".position_lane", ".normal_offset"), drop = FALSE]
  geometry
}

ggchord_body_position_records <- function(plan, layout) {
  if (!length(plan$units)) return(NULL)
  records <- ggchord_rbind_fill(lapply(plan$units, function(unit) {
    spec <- plan$specs[[unit$layer]]
    declaration <- if (spec$origin == "explicit") unit$strategy else NA_character_
    coords <- unit$data
    lengths <- unname(layout$sequence_reference$lens[unit$sid])
    pos <- ggchord_feature_label_position(coords[1L, , drop = FALSE], lengths,
      "middle", coords$strand[1L])
    frame <- ggchord_panel_backbone_frame(layout, unit$sid, pos)
    point <- as.numeric(frame$xy + frame$normal * unit$center * plan$metric)
    if (length(point) != 2L) point <- c(NA_real_, NA_real_)
    data.frame(owner_layer = unit$layer, entity_id = paste(unit$entity, collapse = ", "),
      placement_unit_id = unit$id, reference_id = unit$source,
      display_instance = unit$instance, declared_position = declaration,
      resolved_position = unit$strategy, default_origin = spec$origin,
      body_region = unit$region, partition = unit$partition, position_lane = unit$lane,
      position_frame = unit$frame, normal_offset_mm = unit$center, tangent_offset_mm = 0,
      anchor_owner = unit$anchor_owner %||% NA_character_,
      status = "placed", reason_code = NA_character_,
      source_anchor = I(list(list(accver = unit$source, intervals = unit$source_bounds))),
      source_members = I(list(unit$members)),
      display_anchor = I(list(setNames(point, c("x", "y")))), stringsAsFactors = FALSE)
  }))
  rownames(records) <- NULL
  records
}
