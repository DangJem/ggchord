ggchord_label_occupied_choices <- function(choices, requests, indices) {
  ggchord_rbind_fill(lapply(indices, function(i) {
    box <- choices[[i]]$box
    if (!NROW(box)) return(NULL)
    box$request_id <- requests[[i]]$row$request_id
    box$allow_overlap <- !requests[[i]]$center && requests[[i]]$allow_overlap
    box
  })) %||% ggchord_text_boxes(data.frame())
}

ggchord_label_choice_conflicts <- function(choices, requests) {
  out <- rep(list(character()), length(choices))
  placed <- which(vapply(choices, function(x) NROW(x$box) > 0L, logical(1)))
  if (length(placed) < 2L) return(out)
  ids <- vapply(requests, function(r) r$row$request_id, character(1))
  for (a in seq_len(length(placed) - 1L)) for (b in seq.int(a + 1L, length(placed))) {
    i <- placed[a]; j <- placed[b]
    if (!ggchord_boxes_overlap_any(choices[[i]]$box, choices[[j]]$box)) next
    out[[i]] <- c(out[[i]], ids[j]); out[[j]] <- c(out[[j]], ids[i])
  }
  out
}

ggchord_inner_callout_option <- function(candidate, r, anchor, tracks, metrics, paint, leaders) {
  mm <- 1 / 25.4
  radius <- sqrt(sum(r$display^2))
  point <- c(candidate$row$x, candidate$row$y) / metrics
  angle <- atan2(point[2L], point[1L]) - anchor
  along <- atan2(sin(angle), cos(angle))
  radial <- sqrt(sum(point^2))
  route <- candidate$route
  lateral <- ggchord_label_leader_lateral(route, r$normal)
  length <- sum(sqrt((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2))
  crossing <- ggchord_inner_leader_hits(route, paint) +
    ggchord_inner_leader_hits(leaders, ggchord_label_route_boxes(candidate$box))
  outward <- candidate$region == "inside" && r$strategy$side == "both" && radial > radius
  slanted <- candidate$region == "inside" && lateral > .01 * mm
  list(angle = along, radius = radial,
    track = if (candidate$region == "outside") 0L else as.integer(which.min(abs(tracks - radial))),
    box = candidate$box, line = route,
    box_bounds = c(min(candidate$box$xmin), max(candidate$box$xmax),
      min(candidate$box$ymin), max(candidate$box$ymax)),
    line_bounds = if (NROW(route)) c(range(c(route$x0, route$x1)), range(c(route$y0, route$y1))) else
      c(Inf, -Inf, Inf, -Inf),
    cost = (.14 * length + .23 * abs(along) * radial + .8 * lateral) / mm +
      6 * crossing + 32 * outward + 40 * slanted +
      8 * (match(candidate$region, r$regions) - 1L), candidate = candidate)
}

# A crowded sector shares candidate text rings before any member reserves
# them. The ordinary solution is only a feasible seed and remains an option.
ggchord_label_refine_inner <- function(choices, requests, layout, resources) {
  if (!isTRUE(layout$circular) ||
      abs(diff(resources$metrics)) / max(resources$metrics) >= .01) return(choices)
  linked <- which(vapply(seq_along(requests), function(i) {
    r <- requests[[i]]
    !is.null(choices[[i]]$row) && choices[[i]]$region %in% c("inside", "outside") &&
      r$kind == "feature" && "inside" %in% r$regions && r$leader == "auto" &&
      (choices[[i]]$region != "outside" ||
        match("inside", r$regions) < match("outside", r$regions)) &&
      r$strategy$orientation %in% c("auto", "feature", "tangent") &&
      !r$style_locked && !r$parse && !length(choices[[i]]$conflicts)
  }, logical(1)))
  if (length(linked) < 2L) return(choices)
  mm <- 1 / 25.4
  metrics <- resources$metrics
  resources$static_boxes <- ggchord_rbind_fill(list(resources$static_boxes,
    resources$center_boxes)) %||% ggchord_text_boxes(data.frame())
  samples <- lapply(requests[linked], function(r) {
    row <- r$row
    row$text <- row$label; row$text_x <- row$text_y <- row$text_angle <- 0
    row$hjust <- row$vjust <- .5
    ggchord_text_boxes(row, units_per_inch = 1)
  })
  names(samples) <- linked
  angles <- vapply(requests[linked], function(r) atan2(r$display[2L], r$display[1L]), numeric(1))
  radii <- vapply(requests[linked], function(r) sqrt(sum(r$display^2)), numeric(1))
  widths <- vapply(samples, function(b) b$w, numeric(1))
  grouping <- vapply(requests[linked], function(r)
    paste(r$row$accver, r$priority, sep = "/"), character(1))
  groups <- unlist(lapply(split(seq_along(linked), grouping), function(at) {
    if (length(at) < 2L) return(list())
    sectors <- ggchord_circular_callout_groups(angles[at],
      (widths[at] / 2 + mm) / pmax(radii[at], mm), max_group = Inf)
    lapply(sectors[lengths(sectors) >= 2L], function(sector) linked[at[sector]])
  }), recursive = FALSE)
  for (group in groups) {
    # Derive common radii from the actual centre-facing owner surfaces and
    # the measured text height, rather than each word's earlier greedy slot.
    heights <- vapply(samples[as.character(group)], function(b) b$h, numeric(1))
    padding <- vapply(requests[group], function(r) r$strategy$padding, numeric(1)) * mm
    pitch <- max(heights + padding) + .4 * mm
    inner <- vapply(group, function(i) {
      r <- requests[[i]]
      own <- which(resources$polygon_owners %in% r$record$anchor_owner &
        resources$polygons_source_rows %in% r$matched)
      if (!length(own)) return(sqrt(sum(r$display^2)))
      min(vapply(resources$polygons[own], function(p) min(sqrt(p$x^2 + p$y^2)), numeric(1)))
    }, numeric(1))
    roots <- inner - (heights + padding) / 2 - .25 * mm
    tracks <- sort(unique(as.vector(outer(roots, (0:7) * pitch, "-"))), decreasing = TRUE)
    tracks <- tracks[tracks > resources$center_radius * mm]
    if (!length(tracks)) next
    # Nearly coincident grids describe one readable text ring.
    shared <- tracks[1L]
    for (r in tracks[-1L]) if (tail(shared, 1L) - r >= .6 * pitch) shared <- c(shared, r)
    other_indices <- setdiff(seq_along(choices), group)
    others <- choices[other_indices]
    occupied <- ggchord_label_occupied_choices(choices, requests, other_indices)
    paint <- ggchord_label_route_boxes(occupied)
    leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% resources$leaders
    anchors <- vapply(requests[group], function(r) atan2(r$display[2L], r$display[1L]), numeric(1))
    options <- lapply(seq_along(group), function(j) {
      i <- group[j]
      r <- requests[[i]]
      original <- choices[[i]]
      radius <- sqrt(sum(r$display^2))
      describe <- function(candidate)
        ggchord_inner_callout_option(candidate, r, anchors[j], shared, metrics, paint, leaders)
      initial <- describe(original)
      offset <- r$strategy$offset * mm
      delta <- shared - radius
      allowed <- abs(delta) >= offset - 1e-8
      if (r$strategy$side == "positive") allowed <- allowed & delta > 0
      else allowed <- allowed & shared <= inner[j] - (heights[j] + padding[j]) / 2 - .1 * mm
      # Match the ordinary bounded inward search; explicit inward-only
      # requests may use the rest of the available disk.
      allowed <- allowed & (delta >= 0 | -delta <= ggchord_label_inner_depth(r, radius))
      rings <- head(shared[allowed], 8L)
      shifts <- c(0, -.25, .25, -.44, .44) * samples[[as.character(i)]]$w
      positions <- expand.grid(radius = rings, shift = shifts)
      if (!nrow(positions)) return(list(initial))
      positions <- positions[order(abs(positions$radius - radius) + abs(positions$shift)), ]
      variant <- if (original$region == "inside")
        data.frame(label = original$row$label, size = original$row$size) else
        data.frame(label = r$row$label, size = r$row$size)
      frame <- ggchord_label_region_frame(r, layout, metrics)
      cache <- new.env(parent = emptyenv())
      proposals <- lapply(seq_len(nrow(positions)), function(k) {
        theta <- anchors[j] + positions$shift[k] / positions$radius[k]
        slot <- data.frame(x = positions$radius[k] * cos(theta),
          y = positions$radius[k] * sin(theta), just = .5, vjust = .5)
        displacement <- sum((c(slot$x, slot$y) - r$display) * r$normal)
        if (abs(displacement) + 1e-8 < offset ||
            (r$strategy$side == "positive" && displacement < 0) ||
            (r$strategy$side == "negative" && displacement > 0)) return(NULL)
        candidate <- ggchord_label_candidate(r, slot, "tangent", "arc", r$row$fontface,
          metrics, variant, c(0, 0), padding[j] / 2, cache)
        if (!NROW(candidate$box) ||
            !is.null(ggchord_label_hard_failure(r, candidate$box, "inside", frame, resources)) ||
            ggchord_boxes_overlap_any(candidate$box, occupied)) return(NULL)
        candidate$region <- "inside"; candidate$arrangement <- "local"
        candidate$contained <- FALSE; candidate$fit <- if (original$region == "inside") original$fit else "none"
        candidate$conflicts <- character()
        candidate$rejected <- original$rejected[names(original$rejected) != "inside"]
        geometry <- ggchord_label_resolved_geometry(r, candidate, layout, resources)$draw
        route <- ggchord_annotation_segments(geometry[geometry$.component == "leader", , drop = FALSE], metrics)
        if (NROW(route) != 1L || ggchord_label_leader_lateral(route, r$normal) > .01 * mm ||
            ggchord_inner_leaders_cross(route, leaders)) return(NULL)
        candidate$route <- route
        candidate$route_conflicts <- as.integer(ggchord_inner_leader_hits(route, paint)) +
          as.integer(ggchord_inner_leader_hits(leaders, ggchord_label_route_boxes(candidate$box)))
        candidate$route_cost <- 6 * candidate$route_conflicts +
          .14 * sum(sqrt((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2)) / mm
        describe(candidate)
      })
      c(list(initial), Filter(Negate(is.null), proposals))
    })
    improved <- ggchord_choose_circular_callouts(options, anchors, beam_width = 48L, ordered = TRUE)
    selected <- improved %||% rep(1L, length(group))
    needs_fallback <- any(vapply(seq_along(group), function(j) {
      candidate <- options[[j]][[selected[j]]]$candidate
      r <- requests[[group[j]]]
      point <- c(candidate$row$x, candidate$row$y) / metrics
      candidate$region == "inside" && (
        (r$strategy$side == "both" && sqrt(sum(point^2)) > sqrt(sum(r$display^2))) ||
        ggchord_label_leader_lateral(candidate$route, r$normal) > .01 * mm)
    }, logical(1)))
    if (needs_fallback) {
      # Inside and permitted outside alternatives participate in the same
      # assignment. Prepare the existing perimeter and the group's fallback
      # requests together, rather than using whatever space a prior layer left.
      outside <- union(which(vapply(choices, function(x) identical(x$region, "outside"), logical(1))),
        group[vapply(requests[group], function(r) "outside" %in% r$regions, logical(1))])
      exterior <- resources
      if (length(outside)) {
        proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
        exterior$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
        exterior$leaders <- leaders
      }
      for (j in seq_along(group)) {
        r <- requests[[group[j]]]
        if (!"outside" %in% r$regions || choices[[group[j]]]$region == "outside") next
        outer_request <- r
        outer_request$regions <- "outside"
        outer <- ggchord_label_pick(outer_request, layout, exterior, occupied)
        if (is.null(outer$row) || length(outer$conflicts)) next
        outer$rejected <- choices[[group[j]]]$rejected
        outer$rejected["inside"] <- "leader_conflict"
        option <- ggchord_inner_callout_option(outer, r, anchors[j], shared, metrics, paint, leaders)
        options[[j]][[length(options[[j]]) + 1L]] <- option
      }
      improved <- ggchord_choose_circular_callouts(options, anchors, beam_width = 48L, ordered = TRUE)
    }
    if (!is.null(improved)) choices[group] <- Map(function(pool, i) pool[[i]]$candidate, options, improved)
  }
  choices
}

# A joint inside solution may retain an outward seed when neighbouring
# inward rays are blocked. Prefer a declared exterior fallback to pointing
# back toward the backbone from the wrong side of an interior owner.
ggchord_label_recover_owner_side <- function(choices, requests, layout, resources, sequence) {
  if (!isTRUE(layout$circular)) return(choices)
  metrics <- resources$metrics
  outward <- vapply(seq_along(choices), function(i) {
    r <- requests[[i]]
    selected <- choices[[i]]
    identical(selected$region, "inside") && r$kind == "feature" &&
      !is.na(r$record$anchor_owner) && identical(r$record$body_region, "inside") &&
      !r$style_locked && r$leader == "auto" && r$strategy$side == "both" &&
      "outside" %in% r$regions &&
      sqrt(sum((c(selected$row$x, selected$row$y) / metrics)^2)) >
        sqrt(sum(r$display^2)) + 1e-8
  }, logical(1))
  if (!any(outward)) return(choices)
  exterior <- which(outward | vapply(choices, function(x)
    identical(x$region, "outside"), logical(1)))
  proposed <- lapply(requests[exterior], function(r) {
    r$regions <- "outside"
    r
  })
  resources$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
  for (i in sequence[outward[sequence]]) {
    others <- setdiff(seq_along(choices), i)
    occupied <- ggchord_label_occupied_choices(choices, requests, others)
    resources$leaders <- ggchord_rbind_fill(lapply(choices[others], `[[`, "route")) %||%
      data.frame(x0 = numeric(), y0 = numeric(), x1 = numeric(), y1 = numeric())
    request <- requests[[i]]
    request$regions <- "outside"
    alternative <- ggchord_label_pick(request, layout, resources, occupied)
    if (is.null(alternative$row) || length(alternative$conflicts)) next
    alternative$rejected <- choices[[i]]$rejected
    alternative$rejected["inside"] <- "owner_side_preference"
    choices[[i]] <- alternative
  }
  choices
}

# Hypothetical fallbacks must not leave holes in the final perimeter queue.
# Reflow only the selected outside requests, keeping the shared inside result.
ggchord_label_reflow_outer <- function(choices, requests, layout, resources, sequence) {
  outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
  if (!length(outside)) return(choices)
  other_indices <- setdiff(seq_along(choices), outside)
  others <- choices[other_indices]
  occupied <- ggchord_label_occupied_choices(choices, requests, other_indices)
  resources$leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% resources$leaders
  proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
  resources$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
  revised <- choices
  for (i in sequence[sequence %in% outside]) {
    request <- requests[[i]]
    request$regions <- "outside"
    selected <- ggchord_label_pick(request, layout, resources, occupied)
    if (is.null(selected$row)) return(choices)
    selected$rejected <- choices[[i]]$rejected
    revised[[i]] <- selected
    box <- selected$box
    box$request_id <- request$row$request_id
    box$allow_overlap <- request$allow_overlap
    occupied <- ggchord_rbind_fill(list(occupied, box))
    resources$leaders <- ggchord_rbind_fill(list(resources$leaders, selected$route))
  }
  original_conflicts <- ggchord_label_choice_conflicts(choices, requests)
  revised_conflicts <- ggchord_label_choice_conflicts(revised, requests)
  if (sum(lengths(revised_conflicts)) > sum(lengths(original_conflicts))) choices else revised
}
