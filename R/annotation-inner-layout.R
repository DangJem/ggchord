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
  bounds <- vapply(choices[placed], function(choice) {
    box <- choice$box
    c(min(box$xmin), max(box$xmax), min(box$ymin), max(box$ymax))
  }, numeric(4))
  for (a in seq_len(length(placed) - 1L)) {
    rest <- seq.int(a + 1L, length(placed))
    near <- bounds[1L, a] <= bounds[2L, rest] & bounds[2L, a] >= bounds[1L, rest] &
      bounds[3L, a] <= bounds[4L, rest] & bounds[4L, a] >= bounds[3L, rest]
    i <- placed[a]
    for (j in placed[rest[is.na(near) | near]]) {
      if (!ggchord_boxes_overlap_any(choices[[i]]$box, choices[[j]]$box)) next
      out[[i]] <- c(out[[i]], ids[j])
      out[[j]] <- c(out[[j]], ids[i])
    }
  }
  out
}

ggchord_inward_stem <- function(route, normal) {
  if (!NROW(route) || nrow(route) > 2L) return(FALSE)
  delta <- c(route$x1[1L] - route$x0[1L], route$y1[1L] - route$y0[1L])
  sum(delta * normal) < 0 && abs(delta[1L] * normal[2L] - delta[2L] * normal[1L]) <= .01 / 25.4
}

# Midpoint and repair rings have independent track identities. The same
# classification applies when a previously evaluated option is reused.
ggchord_inner_callout_track <- function(radial, tracks, min_step) {
  diffs <- abs(tracks - radial)
  best <- which.min(diffs)
  if (is.finite(min_step) && min_step > 0 && diffs[best] > .25 * min_step)
    return(10000L + as.integer(round(radial / max(1e-6, .25 * min_step))))
  as.integer(best)
}

ggchord_inner_callout_option <- function(candidate, r, anchor, tracks, metrics, paint,
    leaders, crossing_cost, uniform, score_route = FALSE, clearance = 0,
    paint_geometry = NULL, leader_bounds = NULL, track_step = NULL) {
  mm <- 1 / 25.4
  radius <- sqrt(sum(r$display^2))
  point <- c(candidate$row$x, candidate$row$y) / metrics
  angle <- atan2(point[2L], point[1L]) - anchor
  along <- atan2(sin(angle), cos(angle))
  radial <- sqrt(sum(point^2))
  route <- candidate$route
  ink <- ggchord_label_route_boxes(candidate$box)
  if (clearance > 0) ink <- ggchord_expand_route_ink(ink, clearance)
  lateral <- ggchord_label_leader_lateral(route, r$normal)
  length <- sum(sqrt((route$x1 - route$x0)^2 + (route$y1 - route$y0)^2))
  crossing <- ggchord_inner_leader_hits(route, paint, box_geometry = paint_geometry) +
    ggchord_inner_leader_hits(leaders, ink, route_bounds = leader_bounds)
  if (score_route) {
    candidate$route_conflicts <- crossing
    candidate$route_cost <- 6 * crossing + .14 * length / mm
  }
  outward <- candidate$region == "inside" && r$strategy$side == "both" && radial > radius
  bent <- isTRUE(candidate$inner_elbow) && NROW(route) == 2L
  slanted <- !bent && candidate$region == "inside" && lateral > .01 * mm
  slide <- abs(along) * radial / mm
  # Penalise a conspicuous displacement even when it buys several small
  # improvements elsewhere in the group.
  excess_slide <- if (candidate$region == "inside" && !uniform && !bent) pmax(0, slide - 4) else 0
  track_id <- 0L
  if (candidate$region != "outside" && length(tracks)) {
    min_step <- track_step %||% if (length(tracks) > 1L) min(abs(diff(sort(tracks)))) else Inf
    track_id <- ggchord_inner_callout_track(radial, tracks, min_step)
  }
  list(angle = along, radius = radial,
    track = track_id,
    box = candidate$box, ink = if (uniform) candidate$box else ink, line = route,
    box_bounds = c(min(candidate$box$xmin), max(candidate$box$xmax),
      min(candidate$box$ymin), max(candidate$box$ymax)),
    line_bounds = if (NROW(route)) c(range(c(route$x0, route$x1)), range(c(route$y0, route$y1))) else
      c(Inf, -Inf, Inf, -Inf),
    cost = (.32 * length + (if (bent) .12 else .8) * lateral) / mm + .16 * slide +
      as.integer(bent) + excess_slide^2 / 12 +
      crossing_cost * crossing + 32 * outward + 40 * slanted +
      (if (uniform) 8 else 12) * (match(candidate$region, r$regions) - 1L), crossing = crossing,
    candidate = candidate)
}

# Reuse a sector's trial slots only while all changes stay outside the
# previous glyph/leader footprint. A moving obstacle invalidates both its
# former and its new extent. Keep the most recent sector for each first label.
ggchord_inner_trial_scene <- function(resources, other) {
  polygons <- lapply(resources$polygons, function(p) p[c("x", "y")])
  labels <- lapply(other, function(choice) list(box = choice$box, route = choice$route))
  bounds <- t(vapply(labels, function(label) {
    box <- label$box
    line <- label$route
    corners <- if (NROW(box)) ggchord_boxes_corners(box) else matrix(numeric(), 0L, 2L)
    c(min(Inf, box$xmin, corners[,1L], line$x0, line$x1),
      max(-Inf, box$xmax, corners[,1L], line$x0, line$x1),
      min(Inf, box$ymin, corners[,2L], line$y0, line$y1),
      max(-Inf, box$ymax, corners[,2L], line$y0, line$y1))
  }, numeric(4)))
  list(shapes = c(polygons, labels), bounds = rbind(unname(as.matrix(resources$polygon_bounds)),
    unname(bounds)), fixed = resources[c("metrics", "backbones", "static_boxes", "xlim",
      "ylim", "canvas", "center_circle", "brackets", "leaders")])
}

ggchord_inner_trial_changes <- function(before, after) {
  if (is.null(before) || !identical(before$fixed, after$fixed) ||
      length(before$shapes) != length(after$shapes)) return(NULL)
  changed <- !vapply(seq_along(after$shapes), function(i)
    identical(before$shapes[[i]], after$shapes[[i]]), logical(1))
  rbind(before$bounds[changed,,drop=FALSE], after$bounds[changed,,drop=FALSE])
}

ggchord_inner_trial_matches <- function(memo, signature, keys, dirty, corridor, metrics) {
  match <- rep(NA_integer_, length(keys))
  if (is.null(memo) || is.null(dirty) || !identical(signature, memo$signature)) return(match)
  match <- match(keys, memo$keys)
  scope <- memo$scope[match,,drop=FALSE]
  tol <- 1e-7
  touched <- rep(FALSE, length(keys))
  for (i in seq_len(nrow(dirty))) {
    d <- dirty[i, ]
    touched <- touched | (scope[,1L] <= d[2L] + tol & scope[,2L] >= d[1L] - tol &
      scope[,3L] <= d[4L] + tol & scope[,4L] >= d[3L] - tol)
  }
  if (!identical(corridor, memo$corridor)) {
    prior <- memo$corridor %||% c(0, Inf)
    next_band <- corridor %||% c(0, Inf)
    # The glyphs lie within the stored rectangle. If a radial boundary
    # swept through its range, let the exact per-glyph test decide again.
    near <- sqrt((pmax(0, scope[,1L], -scope[,2L]) * metrics[1L])^2 +
      (pmax(0, scope[,3L], -scope[,4L]) * metrics[2L])^2)
    far <- sqrt((pmax(abs(scope[,1L]), abs(scope[,2L])) * metrics[1L])^2 +
      (pmax(abs(scope[,3L]), abs(scope[,4L])) * metrics[2L])^2)
    for (i in 1:2) if (prior[i] != next_band[i]) touched <- touched |
      (near <= max(prior[i], next_band[i]) + tol & far >= min(prior[i], next_band[i]) - tol)
  }
  match[is.na(touched) | touched] <- NA_integer_
  match
}

# Check the small set of words involved in an observed collision jointly.
# Trying the nearest text slots first keeps an unaffected neighbour in place
# whenever moving just one of the two parties frees the ray.
ggchord_clear_corridor_combination <- function(options, anchors) {
  if (length(options) > 3L) return(NULL)
  pools <- lapply(options, function(pool) {
    point <- function(x) c(x$candidate$row$x, x$candidate$row$y)
    origin <- point(pool[[1L]])
    safe <- Filter(function(x) x$crossing == 0L && x$candidate$region == "inside", pool)
    distance <- vapply(safe, function(x) sum((point(x) - origin)^2), numeric(1))
    safe[order(distance)]
  })
  if (!all(lengths(pools))) return(NULL)
  fields <- c("xmin", "xmax", "ymin", "ymax", "cx", "cy", "angle", "ow", "oh")
  packed <- lapply(pools, function(pool) list(
    box = ggchord_callout_pack(pool, "box", fields),
    ink = ggchord_callout_pack(pool, "ink", fields[5:9]),
    line = ggchord_callout_pack(pool, "line", c("x0", "y0", "x1", "y1")),
    box_bounds = vapply(pool, `[[`, numeric(4), "box_bounds"),
    line_bounds = vapply(pool, `[[`, numeric(4), "line_bounds"),
    angle = vapply(pool, `[[`, numeric(1), "angle"),
    track = vapply(pool, `[[`, integer(1), "track")))
  anchors <- (anchors - anchors[1L]) %% (2 * pi)
  pair_cache <- new.env(parent = emptyenv())
  cache_pairs <- prod(as.double(lengths(pools))) > 1e4
  compatible <- function(left, right, bs, i, j) {
    reverse <- left$track > 0L & left$track == right$track[bs] &
      (anchors[i] + left$angle - anchors[j] - right$angle[bs]) * sign(j - i) > 0
    ggchord_callout_batch(left, right, bs, reverse, ordered = TRUE, crossing_cost = 1) == 0
  }
  search <- function(available, chosen) {
    pending <- which(is.na(chosen))
    if (!length(pending)) return(Map(function(pool, i) pool[[i]]$candidate, pools, chosen))
    i <- pending[which.min(lengths(available[pending]))]
    for (index in available[[i]]) {
      left <- pools[[i]][[index]]
      rest <- available
      for (j in setdiff(pending, i)) {
        bs <- rest[[j]]
        right <- packed[[j]]
        # The first choice is visited once. Deeper branches can repeatedly
        # test the same pair of remaining words against different subsets.
        if (cache_pairs && length(pending) < length(pools)) {
          key <- paste(i, index, j, sep = "/")
          safe <- pair_cache[[key]] %||% rep(NA, length(right$track))
          missing <- bs[is.na(safe[bs])]
          if (length(missing)) {
            safe[missing] <- compatible(left, right, missing, i, j)
            pair_cache[[key]] <- safe
          }
          rest[[j]] <- bs[safe[bs]]
        } else {
          rest[[j]] <- bs[compatible(left, right, bs, i, j)]
        }
        if (!length(rest[[j]])) break
      }
      if (!all(lengths(rest[pending]))) next
      trial <- chosen
      trial[i] <- index
      solution <- search(rest, trial)
      if (!is.null(solution)) return(solution)
    }
    NULL
  }
  search(lapply(pools, seq_along), rep(NA_integer_, length(pools)))
}

# A crowded sector shares candidate text rings before any member reserves
# them. The ordinary solution is only a feasible seed and remains an option.
ggchord_label_refine_inner <- function(choices, requests, layout, resources, repair_ids = NULL,
    clear_corridor = FALSE) {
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
  repair <- !is.null(repair_ids)
  if (repair) linked <- intersect(linked, repair_ids)
  if (!length(linked)) return(choices)
  mm <- 1 / 25.4
  metrics <- resources$metrics
  resources$static_boxes <- ggchord_rbind_fill(list(resources$static_boxes,
    resources$center_boxes)) %||% ggchord_text_boxes(data.frame())
  body <- if (length(resources$polygons)) list(
    bounds = as.double(as.matrix(resources$polygon_bounds)),
    x = lapply(resources$polygons, function(p) as.double(p$x)),
    y = lapply(resources$polygons, function(p) as.double(p$y)))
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
  centres <- vapply(choices[linked], function(x)
    sqrt(sum((c(x$row$x, x$row$y) / metrics)^2)), numeric(1))
  slides <- vapply(seq_along(linked), function(j) {
    x <- choices[[linked[j]]]$row
    d <- atan2(x$y / metrics[2L], x$x / metrics[1L]) - angles[j]
    abs(atan2(sin(d), cos(d)))
  }, numeric(1))
  grouping <- vapply(requests[linked], function(r)
    paste(r$row$seq_id, r$priority, sep = "/"), character(1))
  groups <- unlist(lapply(split(seq_along(linked), grouping), function(at) {
    # A run of repeated names reads through its ordered fan. Keep the
    # common physical pitch and avoid stretching its search into sectors
    # reached only by a previously displaced copy.
    labels <- vapply(requests[linked[at]], function(r) r$row$label, character(1))
    near <- ggchord_circular_callout_groups(angles[at],
      (widths[at] / 2 + mm) / pmax(mm, radii[at]), max_group = Inf)
    repeat_sectors <- Filter(function(sector) any(table(labels[sector]) >= 3L), near)
    repeated <- lapply(repeat_sectors, function(sector)
      list(indices = linked[at[sector]], uniform = TRUE))
    at <- at[setdiff(seq_along(at), unlist(repeat_sectors, use.names = FALSE))]
    if (!length(at)) return(repeated)
    inside <- vapply(choices[linked[at]], function(x) x$region == "inside", logical(1))
    radius <- pmax(mm, pmin(radii[at], centres[at]))
    reach <- (widths[at] / 2 + mm) / radius + ifelse(inside, slides[at], 0)
    sectors <- ggchord_circular_callout_groups(angles[at], reach, max_group = if (repair) 5L else Inf)
    c(repeated, lapply(Filter(function(sector) length(sector) >= 2L ||
      any(inside[sector] & slides[at[sector]] * radius[sector] > 4 * mm), sectors),
      function(sector) list(indices = linked[at[sector]], uniform = FALSE)))
  }), recursive = FALSE)
  for (sector in groups) {
    group <- sector$indices
    same_pitch <- sector$uniform
    crossing_cost <- if (repair) 200 else if (same_pitch) 6 else 18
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
    track_step <- if (length(shared) > 1L) min(abs(diff(sort(shared)))) else Inf
    other_indices <- setdiff(seq_along(choices), group)
    others <- choices[other_indices]
    occupied <- ggchord_label_occupied_choices(choices, requests, other_indices)
    trial_obstacles <- ggchord_rbind_fill(list(occupied, resources$static_boxes))
    obstacle_fields <- c("xmin", "xmax", "ymin", "ymax")
    fixed_bounds <- resources$polygon_bounds[obstacle_fields]
    text_bounds <- trial_obstacles[obstacle_fields]
    lines <- resources$backbones
    line_bounds <- ggchord_leader_segment_bounds(lines)
    obstacle_bounds <- as.double(as.matrix(ggchord_rbind_fill(list(
      fixed_bounds, text_bounds, list2DF(line_bounds)))))
    paint <- ggchord_label_route_boxes(occupied)
    clearance <- if (clear_corridor) .08 * mm else 0
    if (clear_corridor) paint <- ggchord_expand_route_ink(paint, clearance)
    leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% resources$leaders
    paint_geometry <- ggchord_leader_box_geometry(paint)
    leader_bounds <- ggchord_leader_segment_bounds(leaders)
    anchors <- vapply(requests[group], function(r) atan2(r$display[2L], r$display[1L]), numeric(1))
    reuse <- resources$gap_cache
    if (!is.null(reuse)) {
      key <- paste(group[1L], repair, clear_corridor, sep = "/")
      scene <- ggchord_inner_trial_scene(resources, others)
      prior <- reuse$sectors[[key]]
      dirty <- ggchord_inner_trial_changes(prior$scene, scene)
      # Corridor repairs test expanded painted glyphs. Their rotated
      # envelope can extend beyond the unexpanded word by sqrt(2) * clearance.
      if (!is.null(dirty) && clearance > 0)
        dirty <- sweep(dirty, 2L, sqrt(2) * clearance * c(-1, 1, -1, 1), "+")
      saved <- new.env(parent = emptyenv())
    }
    options <- lapply(seq_along(group), function(j) {
      i <- group[j]
      r <- requests[[i]]
      original <- choices[[i]]
      radius <- sqrt(sum(r$display^2))
      describe <- function(candidate, score_route = FALSE)
        ggchord_inner_callout_option(candidate, r, anchors[j], shared, metrics, paint,
          leaders, crossing_cost, same_pitch, score_route, clearance,
          paint_geometry, leader_bounds, track_step)
      initial <- describe(original)
      offset <- r$strategy$offset * mm
      delta <- shared - radius
      allowed <- abs(delta) >= offset - 1e-8
      if (r$strategy$side == "positive") allowed <- allowed & delta > 0
      else allowed <- allowed & shared <= inner[j] - (heights[j] + padding[j]) / 2 - .1 * mm
      # Match the ordinary bounded inward search; explicit inward-only
      # requests may use the rest of the available disk.
      allowed <- allowed & (delta >= 0 | -delta <= ggchord_label_inner_depth(r, radius))
      fast_lbl <- ggchord_opt("opt_fast_label_solver", FALSE)
      rings <- head(shared[allowed], if (fast_lbl) 6L else 8L)
      width <- samples[[as.character(i)]]$w
      shifts <- if (same_pitch) c(0, -.25, .25, -.44, .44) * width else if (fast_lbl)
        c(0, -.18, .18, -.38, .38) * width else
        c(0, -.12, .12, -.25, .25, -.44, .44) * width
      if (!same_pitch && (abs(initial$angle) * initial$radius > 4 * mm || initial$crossing)) {
        # A checked seed with a legibility defect benefits from a second
        # set of rows between the shared pitch positions.
        mid <- head(rings, -1L) - diff(-rings) / 2
        rings <- c(rings, head(mid, if (fast_lbl) 2L else 3L))
        if (width > 24 * mm) shifts <- c(shifts, c(-.05, .05) * width)
      }
      bends <- !same_pitch && (length(group) >= 3L || repair)
      if (bends) shifts <- c(shifts, c(-.7, .7, -1, 1) * width)
      if (repair) {
        # Refine only a measured collision. A coarse shared row can leave
        # both the piercing and the pierced name trapped between neighbours.
        bounds <- r$inner_corridor / metrics[1L]
        if (!length(bounds))
          bounds <- c(max(resources$center_radius * mm, radius - 28 * mm), inner[j])
        half <- heights[j] / 2 + .12 * mm
        if (diff(bounds) > 2 * half)
          rings <- unique(c(rings, seq(bounds[2L] - half, bounds[1L] + half, by = if (fast_lbl) -1.3 * mm else -.9 * mm)))
        span <- min(24 * mm, 1.5 * width)
        shifts <- unique(c(shifts, seq(-span, span, length.out = if (fast_lbl) 19L else 35L)))
      }
      positions <- expand.grid(radius = rings, shift = shifts)
      if (clear_corridor) {
        # The free ray can lie beside a neighbour's settled word, away from
        # the original source angle. Include that local grid in the repair.
        half <- heights[j] / 2
        if (diff(bounds) > 2 * half) {
          radial <- unique(c(initial$radius, seq(bounds[1L] + half, bounds[2L] - half,
            by = .6 * heights[j])))
          local <- expand.grid(radius = radial, slide = seq(-24, 24, by = 1.5) * mm)
          local$shift <- (initial$angle + local$slide / initial$radius) * local$radius
          positions <- unique(rbind(positions, local[c("radius", "shift")]))
        }
      }
      if (!nrow(positions)) return(list(initial))
      positions <- positions[order(abs(positions$radius - radius) + abs(positions$shift)), ]
      variant <- if (original$region == "inside")
        data.frame(label = original$row$label, size = original$row$size) else
        data.frame(label = r$row$label, size = r$row$size)
      frame <- ggchord_label_region_frame(r, layout, metrics)
      cache <- new.env(parent = emptyenv())
      theta <- anchors[j] + positions$shift / positions$radius
      x <- positions$radius * cos(theta)
      y <- positions$radius * sin(theta)
      # The sides and offset of a trial are independent of its glyphs.
      # Reject impossible directions before measuring and projecting text.
      displacement <- (x - r$display[1L]) * r$normal[1L] +
        (y - r$display[2L]) * r$normal[2L]
      allowed <- abs(displacement) + 1e-8 >= offset
      if (r$strategy$side == "positive") allowed <- allowed & displacement >= 0
      if (r$strategy$side == "negative") allowed <- allowed & displacement <= 0
      x <- x[allowed]
      y <- y[allowed]
      at <- seq_along(x)
      reused <- integer()
      keys <- sprintf("%a/%a", x, y)
      previous_pose <- NULL
      pose_index <- rep(NA_integer_, length(x))
      prepared <- vector("list", length(x))
      if (!is.null(r$attachments)) {
        pose_request <- r
        pose_request$attachments <- pose_request$regions <- NULL
        pose_signature <- list(pose_request, frame, variant, bends, padding[j], metrics,
          resources[c("polygons", "polygon_bounds", "static_boxes", "backbones",
            "xlim", "ylim", "canvas", "center_circle")])
        previous_pose <- r$attachments$inner_pose_pool
        if (!is.null(previous_pose) && identical(pose_signature, previous_pose$signature))
          pose_index <- match(keys, previous_pose$keys)
      }
      geometry_index <- NULL
      if (!is.null(reuse)) {
        id <- r$row$request_id
        own <- which(resources$polygon_owners %in% r$record$anchor_owner &
          resources$polygons_source_rows %in% r$matched)
        fixed_request <- r
        fixed_request$attachments <- fixed_request$inner_corridor <- NULL
        signature <- list(fixed_request, frame, variant, bends, same_pitch, crossing_cost,
          original$fit, original$region, original$rejected, resources$polygons[own])
        memo <- prior$words[[id]]
        if (!is.null(memo) && identical(signature, memo$signature) &&
            identical(prior$scene$fixed$metrics, scene$fixed$metrics)) {
          # A moved neighbour can invalidate a previous route or footprint
          # test without changing this word's glyphs. Reuse only its measured
          # geometry; re-evaluate every hard constraint and route below.
          geometry_index <- match(keys, memo$keys)
        }
        index <- ggchord_inner_trial_matches(memo, signature, keys, dirty, r$inner_corridor, metrics)
        reused <- which(!is.na(index))
        proposals <- vector("list", length(at))
        scope <- matrix(rep(c(Inf, -Inf, Inf, -Inf), length(at)), ncol = 4L, byrow = TRUE)
        if (length(reused)) {
          scope[reused, ] <- memo$scope[index[reused], , drop = FALSE]
          proposals[reused] <- memo$options[index[reused]]
          for (k in reused) if (!is.null(proposals[[k]])) {
            proposals[[k]]$track <- ggchord_inner_callout_track(
              proposals[[k]]$radius, shared, track_step)
            prepared[k] <- list(proposals[[k]]$candidate)
          }
        }
        at <- which(is.na(index))
        reuse$inner_reused <- (reuse$inner_reused %||% 0L) + length(reused)
      }
      # An unchanged evaluated option already cleared its representative
      # glyph screen; moving obstacles still invalidate its full scope.
      at <- at[ggchord_arc_trial_slots(x[at], y[at], r, variant, frame, metrics,
        padding[j] / 2, cache, trial_obstacles, body)]
      if (!is.null(reuse))
        reuse$inner_evaluated <- (reuse$inner_evaluated %||% 0L) + length(at)
      # Previously evaluated and reusable options need no new geometry.
      batch <- ggchord_arc_slot_batch(x[at], y[at], r, variant, frame, metrics,
        padding[j] / 2, cache, resources, obstacle_bounds)
      routes <- ggchord_arc_slot_routes(batch, x[at], y[at], r, layout, resources,
        bends, cache$lines[[variant$label]], padding[j] / 2)
      fresh <- lapply(seq_along(at), function(b) {
        k <- at[b]
        candidate <- if (!is.na(pose_index[k])) previous_pose$candidates[[pose_index[k]]]
        same_pose <- !is.null(candidate)
        if (is.null(candidate) && !is.null(geometry_index) && !is.na(geometry_index[k]))
          candidate <- memo$options[[geometry_index[k]]]$candidate
        if (is.null(candidate)) {
          slot <- list(x = x[k], y = y[k], just = .5, vjust = .5)
          candidate <- ggchord_label_candidate(r, slot, "tangent", "arc", r$row$fontface,
            metrics, variant, c(0, 0), padding[j] / 2, cache,
            arc_geometry = ggchord_arc_slot_geometry(batch, b))
        }
        if (!NROW(candidate$box)) return(NULL)
        if (!is.null(reuse)) {
          extent <- ggchord_box_corner_extents(candidate$box)
          scope[k, ] <<- c(min(candidate$box$xmin, extent$xmin), max(candidate$box$xmax, extent$xmax),
            min(candidate$box$ymin, extent$ymin), max(candidate$box$ymax, extent$ymax))
        }
        if (!isTRUE(batch$certified[b])) {
          if (!same_pose &&
              !is.null(ggchord_label_hard_failure(r, candidate$box, "inside", frame, resources)))
            return(NULL)
          if (ggchord_boxes_overlap_any(candidate$box, occupied)) return(NULL)
        }
        candidate$region <- "inside"; candidate$arrangement <- "local"
        candidate$contained <- FALSE; candidate$fit <- if (original$region == "inside") original$fit else "none"
        candidate$conflicts <- character()
        candidate$rejected <- original$rejected[names(original$rejected) != "inside"]
        candidate$inner_elbow <- bends
        # A retained geometry has the same attachment and physical route:
        # its signature includes the owner polygons, request, and variant.
        # Recheck the route against the current obstacles below.
        route <- candidate$route %||% ggchord_arc_slot_route(routes, b, metrics) %||%
          ggchord_label_leader_geometry(r, candidate, layout, resources, physical = TRUE)
        if (!is.null(reuse) && NROW(route)) scope[k, ] <<- c(
          min(scope[k, 1L], route$x0, route$x1), max(scope[k, 2L], route$x0, route$x1),
          min(scope[k, 3L], route$y0, route$y1), max(scope[k, 4L], route$y0, route$y1))
        radial_stem <- if (NROW(route) == 2L) ggchord_inward_stem(route, r$normal) else
          NROW(route) == 1L && ggchord_label_leader_lateral(route, r$normal) <= .01 * mm
        if (!radial_stem) return(NULL)
        candidate$route <- route
        if (!is.null(r$attachments)) prepared[k] <<- list(candidate)
        if (any(ggchord_callout_path_contacts(route, leaders)) ||
            (NROW(resources$brackets) && ggchord_inner_leaders_cross(route, resources$brackets))) return(NULL)
        describe(candidate, score_route = TRUE)
      })
      # An early prefilter rejection has no measured scope. Do not retain
      # it across a change of obstacles.
      keep <- sort(c(reused, at))
      if (!is.null(r$attachments))
        r$attachments$inner_pose_pool <- list(signature = pose_signature,
          keys = keys[keep], candidates = prepared[keep])
      if (is.null(reuse)) proposals <- fresh else {
        proposals[at] <- fresh
        saved[[id]] <- list(keys = keys[keep], signature = signature, corridor = r$inner_corridor,
          scope = scope[keep, , drop = FALSE], options = proposals[keep])
      }
      c(list(initial), Filter(Negate(is.null), proposals))
    })
    if (!is.null(reuse)) reuse$sectors[[key]] <- list(scene = scene, words = saved)
    if (clear_corridor) {
      # Every option must clear the stationary words and leaders. Give the
      # two or three moving neighbours enough alternatives to exchange rows.
      solution <- ggchord_clear_corridor_combination(options, anchors)
      if (!is.null(solution)) choices[group] <- solution
      next
    }
    beam_w <- if (ggchord_opt("opt_fast_label_solver", FALSE)) 20L else 48L
    pair_cache <- new.env(parent = emptyenv())
    improved <- ggchord_choose_circular_callouts(options, anchors,
      beam_width = beam_w, ordered = TRUE, crossing_cost = crossing_cost, pair_cache = pair_cache)
    selected <- improved %||% rep(1L, length(group))
    selection <- Map(function(pool, i) pool[[i]], options, selected)
    needs_fallback <- vapply(seq_along(group), function(j) {
      option <- selection[[j]]
      candidate <- option$candidate
      r <- requests[[group[j]]]
      neighbours <- selection[-j]
      ink <- ggchord_rbind_fill(c(list(paint), lapply(neighbours, `[[`, "ink"))) %||% paint
      routes <- ggchord_rbind_fill(c(list(leaders), lapply(neighbours, `[[`, "line"))) %||% leaders
      candidate$region == "inside" && (
        (r$strategy$side == "both" && option$radius > sqrt(sum(r$display^2))) ||
        (!isTRUE(candidate$inner_elbow) &&
          ggchord_label_leader_lateral(candidate$route, r$normal) > .01 * mm) ||
        (!same_pitch && (abs(option$angle) * option$radius > 4 * mm ||
          ggchord_inner_leader_hits(candidate$route, ink) ||
          ggchord_inner_leader_hits(routes, option$ink))))
    }, logical(1))
    can_fallback <- needs_fallback & vapply(requests[group], function(r)
      "outside" %in% r$regions, logical(1))
    if (any(can_fallback)) {
      # Inside and permitted outside alternatives participate in the same
      # assignment. Prepare the existing perimeter and the group's fallback
      # requests together, rather than using whatever space a prior layer left.
      outside <- union(which(vapply(choices, function(x) identical(x$region, "outside"), logical(1))),
        group[can_fallback])
      exterior <- resources
      if (length(outside)) {
        proposed <- lapply(requests[outside], function(r) { r$regions <- "outside"; r })
        exterior$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
        exterior$leaders <- leaders
      }
      added <- FALSE
      for (j in which(can_fallback)) {
        r <- requests[[group[j]]]
        if (choices[[group[j]]]$region == "outside") next
        outer_request <- r
        outer_request$regions <- "outside"
        outer <- ggchord_label_pick(outer_request, layout, exterior, occupied)
        if (is.null(outer$row) || length(outer$conflicts)) next
        outer$rejected <- choices[[group[j]]]$rejected
        outer$rejected["inside"] <- "leader_conflict"
        option <- ggchord_inner_callout_option(outer, r, anchors[j], shared, metrics, paint,
          leaders, crossing_cost, same_pitch, track_step = track_step)
        options[[j]][[length(options[[j]]) + 1L]] <- option
        added <- TRUE
      }
      if (added) improved <- ggchord_choose_circular_callouts(options, anchors,
        beam_width = beam_w, ordered = TRUE, crossing_cost = crossing_cost, pair_cache = pair_cache)
    }
    if (!is.null(improved)) choices[group] <- Map(function(pool, i) pool[[i]]$candidate, options, improved)
  }
  choices
}

# A feasible seed in a crowded region can miss its glyphs along the source
# ray. Retry measured radial candidates against the chosen neighbours before
# allowing a slanted inner route to survive the joint assignment.
ggchord_label_recover_radial <- function(choices, requests, layout, resources, sequence) {
  for (i in sequence) {
    current <- choices[[i]]
    request <- requests[[i]]
    if (!identical(current$region, "inside") || current$row$.label_renderer != "arc" ||
        request$kind != "feature" || request$leader != "auto" || request$style_locked ||
        !NROW(current$route)) next
    at <- setdiff(seq_along(choices), i)
    occupied <- ggchord_label_occupied_choices(choices, requests, at)
    resources$leaders <- ggchord_rbind_fill(lapply(choices[at], `[[`, "route")) %||%
      current$route[0, , drop = FALSE]
    ink <- ggchord_label_route_boxes(occupied)
    hits_text <- function(candidate)
      (NROW(candidate$route) && ggchord_inner_leader_hits(candidate$route, ink)) ||
        ggchord_inner_leader_hits(resources$leaders, ggchord_label_route_boxes(candidate$box))
    slanted <- !isTRUE(current$inner_elbow) &&
      ggchord_label_leader_lateral(current$route, request$normal) > .01 / 25.4
    if (!slanted && !hits_text(current)) next
    # Recheck both directions after the neighbours have taken their positions.
    trial <- ggchord_label_pick(request, layout, resources, occupied, radial_only = TRUE)
    if (length(request$inner_corridor) && hits_text(current) &&
        (is.null(trial$row) || hits_text(trial))) {
      inside <- request
      inside$regions <- "inside"
      bent <- ggchord_label_pick(inside, layout, resources, occupied, inward_elbow = TRUE)
      if (!is.null(bent$row) && !hits_text(bent) && !length(bent$conflicts)) trial <- bent
    }
    if (!slanted && !is.null(trial$row) && hits_text(trial) && "outside" %in% request$regions) {
      outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
      proposed <- lapply(requests[c(outside, i)], function(r) { r$regions <- "outside"; r })
      exterior <- resources
      exterior$outer_seeds <- ggchord_label_outer_seeds(proposed, layout, resources)
      request$regions <- "outside"
      trial <- ggchord_label_pick(request, layout, exterior, occupied)
    }
    if (is.null(trial$row) || length(trial$conflicts) ||
        (!slanted && hits_text(trial)) ||
        !identical(trial$row$label, current$row$label) ||
        (NROW(trial$route) && any(ggchord_callout_path_contacts(trial$route, resources$leaders)))) next
    if (trial$region == "inside") {
      if (!identical(trial$row$size, current$row$size) ||
          (request$strategy$side == "both" &&
            sum((c(trial$row$x, trial$row$y) / resources$metrics - request$display) *
              request$normal) > 1e-8)) next
    } else if (trial$region == "outside") {
      trial$rejected["inside"] <- "radial_leader_conflict"
    }
    choices[[i]] <- trial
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
ggchord_label_reflow_outer <- function(choices, requests, layout, resources, sequence, extra = integer()) {
  outside <- which(vapply(choices, function(x) identical(x$region, "outside"), logical(1)))
  outside <- union(outside, extra)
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
    if (i %in% extra) selected$rejected["inside"] <- "leader_conflict"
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

ggchord_expand_route_ink <- function(box, clearance) {
  if (!NROW(box)) return(box)
  box$ow <- box$ow + 2 * clearance
  box$oh <- box$oh + 2 * clearance
  reach <- (abs(cos(box$angle)) + abs(sin(box$angle))) * clearance
  box$xmin <- box$xmin - reach
  box$xmax <- box$xmax + reach
  box$ymin <- box$ymin - reach
  box$ymax <- box$ymax + reach
  box
}

ggchord_label_route_contacts <- function(solution, clearance = 0) {
  ink <- lapply(solution, function(x) ggchord_label_route_boxes(x$box))
  if (clearance > 0) ink <- lapply(ink, ggchord_expand_route_ink, clearance = clearance)
  words <- which(vapply(ink, NROW, integer(1)) > 0L)
  ink_geometry <- lapply(ink, function(box) if (NROW(box)) ggchord_leader_box_geometry(box))
  bounds <- t(vapply(ink[words], function(box) c(min(box$xmin), max(box$xmax),
    min(box$ymin), max(box$ymax)), numeric(4)))
  routes <- which(vapply(solution, function(x) NROW(x$route) > 0L, logical(1)))
  pairs <- lapply(routes, function(i) {
    line <- solution[[i]]$route
    x <- range(line$x0, line$x1)
    y <- range(line$y0, line$y1)
    other <- words[words != i & bounds[, 1L] <= x[2L] & bounds[, 2L] >= x[1L] &
      bounds[, 3L] <= y[2L] & bounds[, 4L] >= y[1L]]
    route_bounds <- ggchord_leader_segment_bounds(line)
    pierced <- other[vapply(other, function(j)
      ggchord_inner_leader_hits(line, ink[[j]], route_bounds, ink_geometry[[j]]), logical(1))]
    if (length(pierced)) cbind(leader = i, word = pierced)
  })
  do.call(rbind, pairs)
}

# Compare reading space between neighbouring arc names in a crowded sector.
ggchord_label_reading_box <- function(box, margin) {
  margin <- pmax(margin, box$.route_padding %||% 0, na.rm = TRUE)
  box$ow <- box$w + 2 * margin
  box$oh <- box$h + 2 * margin
  box$.route_padding <- margin
  dx <- (abs(cos(box$angle)) * box$ow + abs(sin(box$angle)) * box$oh) / 2
  dy <- (abs(sin(box$angle)) * box$ow + abs(cos(box$angle)) * box$oh) / 2
  box$xmin <- box$cx - dx; box$xmax <- box$cx + dx
  box$ymin <- box$cy - dy; box$ymax <- box$cy + dy
  box
}

# If an arc name just clears the ink of a feature, try a nearby concentric
# row before settling. Keep the original solution when the local annulus is
# full. Its region, source angle, font and neighbours remain fixed.
ggchord_label_space_inner_bodies <- function(choices, requests, layout, resources) {
  metrics <- resources$metrics
  if (abs(diff(metrics)) / max(metrics) >= .01) return(choices)
  near_body <- function(box, gap) ggchord_boxes_hit_features(
    ggchord_label_reading_box(box, gap), resources$polygons,
    bounds = resources$polygon_bounds, tol = 1e-7)
  for (i in seq_along(choices)) {
    r <- requests[[i]]
    x <- choices[[i]]
    if (!identical(x$region, "inside") || r$kind != "feature" || r$leader != "auto" ||
        r$strategy$side == "positive" ||
        r$style_locked || r$parse || r$allow_overlap || length(x$conflicts) ||
        !is.null(r$collective) || !identical(x$row$.label_renderer, "arc") ||
        !ggchord_inward_stem(x$route, r$normal)) next
    height <- max(x$box$h)
    gap <- .85 * height
    if (!near_body(x$box, gap)) next
    others <- choices[-i]
    boxes <- ggchord_rbind_fill(lapply(others, `[[`, "box")) %||% x$box[0, ]
    leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% x$route[0, ]
    lines <- ggchord_rbind_fill(list(leaders, resources$brackets))
    ink <- ggchord_label_route_boxes(boxes)
    point <- c(x$row$x, x$row$y) / metrics
    radius <- sqrt(sum(point^2))
    owner_radius <- sqrt(sum(r$display^2))
    frame <- ggchord_label_region_frame(r, layout, metrics)
    variant <- data.frame(label = x$row$label, size = x$row$size)
    cache <- new.env(parent = emptyenv())
    for (move in c(-.35, .35, -.65, .65, -1, 1) * height) {
      target <- radius + move
      if (target <= 0 || target >= owner_radius ||
          owner_radius - target > ggchord_label_inner_depth(r, owner_radius)) next
      xy <- point * (target / radius)
      if (sum((r$display - xy) * r$normal) < r$strategy$offset / 25.4) next
      slot <- data.frame(x = xy[1L], y = xy[2L], just = x$row$hjust, vjust = x$row$vjust)
      trial <- ggchord_label_candidate(r, slot, "tangent", "arc", x$row$fontface, metrics,
        variant, c(0, 0), x$box$.route_padding[1L], cache)
      if (!NROW(trial$box) || near_body(trial$box, gap) ||
          !is.null(ggchord_label_hard_failure(r, trial$box, "inside", frame, resources)) ||
          ggchord_boxes_overlap_any(ggchord_label_reading_box(trial$box, .5 * height), boxes)) next
      candidate <- x
      candidate$row <- trial$row
      candidate$box <- trial$box
      route <- ggchord_label_leader_geometry(r, candidate, layout, resources, physical = TRUE)
      if (!ggchord_inward_stem(route, r$normal) ||
          any(ggchord_callout_path_contacts(route, leaders)) ||
          (NROW(resources$brackets) && ggchord_inner_leaders_cross(route, resources$brackets)) ||
          ggchord_inner_leader_hits(route, ink) ||
          ggchord_inner_leader_hits(lines, ggchord_label_route_boxes(trial$box))) next
      candidate$route <- route
      choices[[i]] <- candidate
      break
    }
  }
  choices
}

ggchord_label_spread_inner_words <- function(choices, requests, layout, resources) {
  eligible <- which(vapply(seq_along(requests), function(i) {
    r <- requests[[i]]
    x <- choices[[i]]
    identical(x$region, "inside") && r$kind == "feature" && r$leader == "auto" &&
      identical(x$row$.label_renderer, "arc") && !is.null(r$inner_corridor) &&
      !r$allow_overlap && !length(x$conflicts)
  }, logical(1)))
  if (length(eligible) < 3L) return(choices)
  margin <- vapply(choices[eligible], function(x) .38 * x$row$size / 25.4, numeric(1))
  envelopes <- Map(function(i, m) ggchord_label_reading_box(choices[[i]]$box, m), eligible, margin)
  reference <- vapply(requests[eligible], function(r) r$row$seq_id, character(1))
  priority <- vapply(requests[eligible], `[[`, numeric(1), "priority")
  peer <- interaction(reference, priority, drop = TRUE)
  neighbours <- function(j) {
    rest <- setdiff(which(peer == peer[j]), j)
    rest[vapply(envelopes[rest], ggchord_boxes_overlap_any, logical(1), other = envelopes[[j]])]
  }
  contacts <- lapply(seq_along(eligible), neighbours)
  if (!any(lengths(contacts))) return(choices)
  anchor <- vapply(requests[eligible], function(r) atan2(r$display[2L], r$display[1L]), numeric(1))
  reach <- vapply(choices[eligible], function(x) {
    radius <- sqrt(sum((c(x$row$x, x$row$y) / resources$metrics)^2))
    (sum(x$box$w) / 2 + x$row$size / 25.4) / radius
  }, numeric(1))
  sectors <- unlist(lapply(split(seq_along(eligible), peer), function(at)
    lapply(ggchord_circular_callout_groups(anchor[at], reach[at], max_group = Inf),
      function(group) at[group])), recursive = FALSE)
  dense <- unlist(sectors[lengths(sectors) >= 3L], use.names = FALSE)
  ordered <- dense[order(-lengths(contacts)[dense])]
  names(margin) <- vapply(requests[eligible], function(r) r$row$request_id, character(1))
  for (j in ordered) {
    if (!length(neighbours(j))) next
    i <- eligible[j]
    r <- requests[[i]]
    current <- choices[[i]]
    others <- setdiff(seq_along(choices), i)
    occupied <- ggchord_label_occupied_choices(choices, requests, others)
    extra <- unname(margin[occupied$request_id]) + margin[j] - current$box$.route_padding[1L]
    near <- which(is.finite(extra) & peer[match(occupied$request_id, names(margin))] == peer[j])
    occupied[near, ] <- ggchord_label_reading_box(occupied[near, , drop = FALSE], extra[near])
    resources$leaders <- ggchord_rbind_fill(lapply(choices[others], `[[`, "route")) %||% resources$leaders
    r$regions <- "inside"
    trial <- ggchord_label_pick(r, layout, resources, occupied, inward_elbow = TRUE)
    if (is.null(trial$row) || length(trial$conflicts) || trial$route_conflicts > 0L ||
        !identical(trial$row$label, current$row$label) || !identical(trial$row$size, current$row$size)) next
    trial$rejected <- current$rejected
    choices[[i]] <- trial
    envelopes[[j]] <- ggchord_label_reading_box(trial$box, margin[j])
  }
  choices
}

# Free colliding names together inside the same annulus. Leave all other
# labels and their routes in place unless the measured contact count falls.
ggchord_label_clear_corridor_routes <- function(choices, requests, layout, resources) {
  eligible <- which(vapply(seq_along(requests), function(i)
    length(requests[[i]]$inner_corridor) && identical(choices[[i]]$region, "inside") &&
      requests[[i]]$leader == "auto", logical(1)))
  if (length(eligible) < 2L) return(choices)
  hits <- ggchord_label_route_contacts(choices)
  if (!NROW(hits)) return(choices)
  affected <- intersect(eligible, as.integer(hits))
  if (length(affected) < 2L) return(choices)
  trial <- ggchord_label_refine_inner(choices, requests, layout, resources, affected)
  trial_hits <- if (identical(trial, choices)) hits else ggchord_label_route_contacts(trial)
  if (NROW(trial_hits) < NROW(hits)) {
    choices <- trial
    hits <- trial_hits
  }
  # A neighbouring word can occupy the only available text row. Free it
  # with the two parties, keeping their source angles, fonts and annulus.
  # Check a small physical margin while repairing this already blocked lane.
  margin <- .08 / 25.4
  prior_hits <- NROW(hits)
  hits <- ggchord_label_route_contacts(choices, margin)
  current <- hits
  for (j in seq_len(NROW(hits))) {
    pair <- unname(hits[j, ])
    if (!all(pair %in% eligible)) next
    if (!NROW(current)) break
    # Skip pairs that were already separated by an earlier move in this loop
    still_hit <- any((current[, 1L] == pair[1L] & current[, 2L] == pair[2L]) |
                     (current[, 1L] == pair[2L] & current[, 2L] == pair[1L]))
    if (!still_hit) next
    r <- requests[[pair[1L]]]
    peers <- eligible[vapply(requests[eligible], function(p)
      identical(p$record$display_instance, r$record$display_instance) &&
        identical(p$inner_corridor, r$inner_corridor) && p$priority == r$priority,
      logical(1))]
    if (!all(pair %in% peers)) next
    angle <- function(i) atan2(requests[[i]]$display[2L], requests[[i]]$display[1L])
    neighbour <- setdiff(peers, pair)
    distance <- vapply(neighbour, function(i) {
      delta <- angle(i) - vapply(pair, angle, numeric(1))
      min(abs(atan2(sin(delta), cos(delta))))
    }, numeric(1))
    local <- c(pair, head(neighbour[order(distance)], 1L))
    trial <- ggchord_label_refine_inner(choices, requests, layout, resources, local,
      clear_corridor = TRUE)
    if (identical(trial, choices)) next
    remaining <- ggchord_label_route_contacts(trial, margin)
    next_hits <- NROW(ggchord_label_route_contacts(trial))
    if (next_hits < prior_hits || (next_hits == prior_hits && NROW(remaining) < NROW(current))) {
      choices <- trial
      current <- remaining
      prior_hits <- next_hits
    }
  }
  choices
}

# An old perimeter slot can be occupied even though the queue as a whole
# has room. Try moving either party to a permitted exterior slot. Accept
# only a complete queue with fewer pierced labels and no crossed leaders.
ggchord_label_clear_inner_routes <- function(choices, requests, layout, resources, sequence) {
  # A centre-facing lane can rearrange its own words wherever its reference
  # is closed. Only a single-lane reference may reseed the perimeter below.
  bodies <- layout$body_positions
  inside <- which(bodies$resolved_position == "plasmid_inside" & !is.na(bodies$position_lane))
  if (!length(inside)) return(choices)
  lanes <- split(inside, bodies$display_instance[inside])
  single <- names(lanes)[vapply(lanes, function(i)
    length(unique(bodies$normal_offset_mm[i])) == 1L, logical(1))]
  innermost <- unlist(lapply(lanes, function(i) {
    ref <- layout$sequence_reference$refs[[bodies$display_instance[i[1L]]]]
    if (is.null(ref) || !isTRUE(ref$circle) || !ggchord_closed_reference(ref)) return(character())
    centres <- bodies$normal_offset_mm[i]
    bodies$placement_unit_id[i[centres == min(centres)]]
  }), use.names = FALSE)
  eligible <- which(vapply(seq_along(requests), function(i) {
    r <- requests[[i]]
    (r$record$display_instance %in% single || r$record$placement_unit_id %in% innermost) &&
      identical(choices[[i]]$region, "inside") && r$kind == "feature" &&
      r$leader == "auto" && !r$style_locked && r$strategy$side %in% c("both", "negative")
  }, logical(1)))
  if (!length(eligible)) return(choices)
  crossed <- function(solution) {
    routes <- Filter(function(line) NROW(line) > 0L, lapply(solution, `[[`, "route"))
    any(vapply(seq_along(routes), function(j) {
      rest <- do.call(rbind, head(routes, j - 1L))
      NROW(rest) && any(ggchord_callout_path_contacts(routes[[j]], rest))
    }, logical(1)))
  }
  slanted <- function(solution, i) {
    identical(solution[[i]]$region, "inside") && !isTRUE(solution[[i]]$inner_elbow) &&
      ggchord_label_leader_lateral(solution[[i]]$route, requests[[i]]$normal) > .01 / 25.4
  }
  hits <- ggchord_label_route_contacts(choices)
  for (ref in names(lanes)) {
    local <- eligible[vapply(requests[eligible], function(r)
      identical(r$record$display_instance, ref) && !r$allow_overlap, logical(1))]
    if (length(local) < 2L) next
    for (pass in seq_len(2L)) {
      if (!NROW(hits)) break
      pairs <- hits[hits[, "leader"] %in% local & hits[, "word"] %in% local, , drop = FALSE]
      if (!nrow(pairs)) break
      # Several roots can share a blocked exit fan. Move the words occupying
      # those rays together before disturbing the neighbouring source labels.
      counts <- sort(table(pairs[, "word"]), decreasing = TRUE)
      targets <- as.integer(names(counts[counts > 1L]))
      if (length(targets) < 2L) targets <- unique(as.integer(pairs))
      r <- requests
      for (i in targets) r[[i]]$regions <- "inside"
      trial <- ggchord_label_refine_inner(choices, r, layout, resources, targets)
      next_hits <- ggchord_label_route_contacts(trial)
      if (NROW(next_hits) >= NROW(hits)) break
      choices <- trial
      hits <- next_hits
    }
  }
  eligible <- eligible[vapply(requests[eligible], function(r) r$record$display_instance %in% single &&
    r$strategy$side == "both" &&
    "outside" %in% r$regions && match("outside", r$regions) > match("inside", r$regions), logical(1))]
  candidates <- intersect(as.integer(names(sort(table(as.vector(hits)), decreasing = TRUE))), eligible)
  for (i in head(candidates, 4L)) {
    if (!i %in% hits) next
    trial <- ggchord_label_reflow_outer(choices, requests, layout, resources, sequence, extra = i)
    if (!identical(trial[[i]]$region, "outside")) next
    next_hits <- ggchord_label_route_contacts(trial)
    if (NROW(next_hits) >= NROW(hits) || crossed(trial)) next
    choices <- trial
    hits <- next_hits
    if (!NROW(hits)) break
  }
  # Recheck a slanted callout against the final neighbours and perimeter.
  # Keep a simpler route only when it introduces no further text contacts.
  tilted <- eligible[vapply(eligible, function(i) slanted(choices, i), logical(1))]
  for (i in tilted) {
    trial <- ggchord_label_recover_radial(choices, requests, layout, resources, i)
    if (slanted(trial, i))
      trial <- ggchord_label_reflow_outer(choices, requests, layout, resources, sequence, extra = i)
    if (slanted(trial, i)) next
    next_hits <- ggchord_label_route_contacts(trial)
    if (NROW(next_hits) > NROW(hits) || crossed(trial)) next
    choices <- trial
    hits <- next_hits
  }
  choices
}

# Repair a blocked automatic exterior feature by solving its nearest inward
# neighbours together. Accept only a legal replacement of the whole sector.
ggchord_label_recover_blocked_exterior <- function(choices, requests, layout, resources) {
  eligible <- which(vapply(seq_along(requests), function(i) {
    r <- requests[[i]]
    x <- choices[[i]]
    !is.null(x$row) && x$region %in% c("inside", "outside") &&
      r$kind == "feature" && "inside" %in% r$regions && r$leader == "auto" &&
      (!"outside" %in% r$regions ||
        match("inside", r$regions) < match("outside", r$regions)) &&
      r$strategy$orientation %in% c("auto", "feature", "tangent") &&
      !r$style_locked && !r$parse && !r$allow_overlap &&
      is.null(r$collective) && !length(x$conflicts)
  }, logical(1)))
  targets <- eligible[vapply(choices[eligible], function(x) x$region == "outside" &&
    identical(x$arrangement, "contour"), logical(1))]
  if (!length(targets)) return(choices)
  hits <- ggchord_label_route_contacts(choices)
  capacity <- isTRUE(resources$contour_capacity_enabled)
  if (!NROW(hits) && !capacity) return(choices)
  angles <- vapply(requests, function(r) atan2(r$display[2L], r$display[1L]), numeric(1))
  for (i in targets) {
    if (!identical(choices[[i]]$region, "outside")) next
    blocked <- NROW(hits) && i %in% hits[, "leader"]
    if (!blocked) {
      # The final contour pass uses a short radial stem. A deep source
      # can clear the provisional shoulder but pierce an inner word
      # after that stem is shortened. Check the prospective two-leg path
      # before the final perimeter queue is spaced.
      route <- choices[[i]]$route
      if (!capacity || NROW(route) != 2L) next
      root <- c(route$x0[1L], route$y0[1L])
      radius <- sqrt(sum(root^2))
      if (!is.finite(radius) || radius <= 0) next
      shoulder <- root + .ggchord_contour_stem_mm / 25.4 * root / radius
      end <- c(route$x1[2L], route$y1[2L])
      line <- ggchord_leader_polyline_segments(rbind(root, shoulder, end))
      occupied <- ggchord_label_occupied_choices(choices, requests, setdiff(seq_along(choices), i))
      if (!ggchord_inner_leader_hits(line, ggchord_label_route_boxes(occupied))) next
    }
    r <- requests[[i]]
    peers <- setdiff(eligible, i)
    peers <- peers[vapply(requests[peers], function(p)
      identical(p$record$display_instance, r$record$display_instance) &&
        identical(p$inner_corridor, r$inner_corridor) && p$priority == r$priority,
      logical(1))]
    if (!length(peers)) next
    delta <- angles[peers] - angles[i]
    distance <- abs(atan2(sin(delta), cos(delta)))
    local <- c(i, head(peers[order(distance)], 2L))
    trial <- ggchord_label_refine_inner(choices, requests, layout, resources, local,
      clear_corridor = TRUE)
    if (!identical(trial[[i]]$region, "inside")) next
    next_hits <- ggchord_label_route_contacts(trial)
    if (NROW(next_hits) > NROW(hits) || (blocked && NROW(next_hits) == NROW(hits))) next
    changed <- local[!vapply(local, function(j) identical(choices[[j]], trial[[j]]), logical(1))]
    conflicts <- ggchord_label_choice_conflicts(trial, requests)
    if (any(lengths(conflicts[changed]))) next
    legal <- vapply(changed, function(j) {
      line <- trial[[j]]$route
      others <- ggchord_rbind_fill(lapply(trial[-j], `[[`, "route"))
      !NROW(line) || !any(ggchord_callout_path_contacts(line, others))
    }, logical(1))
    if (!all(legal) || (NROW(next_hits) && any(next_hits %in% changed))) next
    choices <- trial
    hits <- next_hits
    if (!NROW(hits) && !capacity) break
  }
  choices
}

# Shorten long cut callouts on their existing perimeter rails. Keep the
# queue order, source anchor, and shared departure.
ggchord_label_compact_outer <- function(choices, requests, layout, resources) {
  route_length <- function(line) {
    sum(sqrt((line$x1 - line$x0)^2 + (line$y1 - line$y0)^2))
  }
  mm <- 1 / 25.4
  lengths <- vapply(choices, function(x) route_length(x$route), numeric(1))
  eligible <- which(vapply(seq_along(choices), function(i) {
    r <- requests[[i]]
    x <- choices[[i]]
    r$kind == "site" && identical(r$record$source_anchor[[1L]]$coordinate_type, "interbase") &&
      r$leader == "auto" && !r$style_locked && !r$parse &&
      identical(x$region, "outside") && identical(x$arrangement, "local") &&
      x$along_axis %in% 1:2 && all(is.finite(x$text_edge)) &&
      all(is.finite(x$departure)) && NROW(x$box) == 1L && !length(x$conflicts) &&
      lengths[i] > max(18 * mm, .6 * sqrt(sum(r$display^2)))
  }, logical(1)))
  for (i in eligible[order(-lengths[eligible])]) {
    r <- requests[[i]]
    current <- choices[[i]]
    along <- current$along_axis
    radial <- 3L - along
    direction <- sign(current$text_edge[radial])
    available <- direction * (current$text_edge[radial] - current$departure[radial])
    inward <- max(0, min(4 * mm, available - .25 * mm))
    frame <- ggchord_label_region_frame(r, layout, resources$metrics)
    others <- choices[-i]
    tangent <- 0
    if (lengths[i] > 1.35 * sqrt(sum(r$display^2))) {
      rail <- Filter(function(x) identical(x$region, "outside") && x$along_axis %in% along &&
        all(is.finite(x$text_edge)) && sign(x$text_edge[radial]) == direction, others)
      neighbours <- vapply(rail, function(x) x$text_edge[along], numeric(1))
      along_delta <- current$departure[along] - current$text_edge[along]
      along_direction <- sign(along_delta)
      gaps <- (neighbours - current$text_edge[along]) * along_direction
      tangent <- along_direction *
        min(4 * mm, abs(along_delta), max(0, min(c(Inf, gaps[gaps >= 0])) - .25 * mm))
    }
    if (max(inward, abs(tangent)) < .5 * mm) next
    boxes <- ggchord_rbind_fill(lapply(others, `[[`, "box")) %||% current$box[0, ]
    leaders <- ggchord_rbind_fill(lapply(others, `[[`, "route")) %||% current$route[0, ]
    ink <- ggchord_label_route_boxes(boxes)
    root <- c(current$route$x0[1L], current$route$y0[1L])
    variant <- data.frame(label = current$row$label, size = current$row$size)
    dimensions <- c(current$box$w, current$box$h)
    padding <- (current$box$ow - current$box$w) / 2
    moves <- if (tangent != 0) rbind(c(1, 1), c(1, 0), c(0, 1), c(.5, .5), c(.25, .25)) else
      cbind(c(1, .5, .25), 0)
    for (j in seq_len(nrow(moves))) {
      shift <- numeric(2L)
      shift[c(radial, along)] <- c(-direction * inward, tangent) * moves[j, ]
      point <- c(current$row$x, current$row$y) / resources$metrics + shift
      slot <- data.frame(x = point[1L], y = point[2L],
        just = current$row$hjust, vjust = current$row$vjust)
      if (sign(point[1L]) != sign(current$row$x)) next
      measured <- ggchord_label_candidate(r, slot, "horizontal", current$row$.label_renderer,
        current$row$fontface, resources$metrics, variant, dimensions, padding, NULL)
      if (!is.null(ggchord_label_hard_failure(r, measured$box, "outside", frame, resources)) ||
          ggchord_boxes_overlap_any(measured$box, boxes)) next
      trial <- current
      trial$row <- measured$row
      trial$box <- measured$box
      trial$text_edge <- current$text_edge + shift
      trial$route <- ggchord_label_leader_route(r, trial, resources, root)
      if (route_length(trial$route) >= lengths[i] - .1 * mm ||
          any(ggchord_callout_path_contacts(trial$route, leaders)) ||
          ggchord_inner_leader_hits(trial$route, ink) ||
          ggchord_inner_leader_hits(leaders, ggchord_label_route_boxes(trial$box))) next
      choices[[i]] <- trial
      break
    }
  }
  choices
}

# Keep the word and its source fixed. Move the shoulder down the existing
# inward ray and clip the final leg at the first glyph of the same word.
ggchord_clear_inner_bend <- function(line, own, ink, barriers, lower_radius, glyphs) {
  root <- c(line$x0[1L], line$y0[1L])
  radius <- sqrt(sum(root^2))
  if (!is.finite(radius) || radius <= lower_radius || !NROW(own) ||
      !ggchord_inward_stem(line, root / radius)) return(NULL)
  inward <- -root / radius
  aims <- cbind(own$cx, own$cy)
  if (NROW(glyphs) == nrow(own)) aims <- aims[nzchar(trimws(glyphs$text)), , drop = FALSE]
  if (!nrow(aims)) return(NULL)
  clearance <- .25 / 25.4
  limit <- min(radius - lower_radius, max(sweep(aims, 2L, root) %*% inward))
  if (limit < clearance) return(NULL)
  best <- NULL
  shortest <- Inf
  for (depth in seq(clearance, limit, by = clearance)) {
    bend <- root + inward * depth
    for (i in seq_len(nrow(aims))) {
      delta <- aims[i, ] - bend
      reach <- sqrt(sum(delta^2))
      if (reach <= clearance || sum(delta * inward) < -clearance) next
      leg <- data.frame(x0 = bend[1L], y0 = bend[2L], x1 = aims[i, 1L], y1 = aims[i, 2L])
      hit <- ggchord_inner_leader_intervals(leg, own)
      if (!nrow(hit)) next
      leg_length <- min(hit$start) * reach - clearance
      if (leg_length <= 0 || depth + leg_length >= shortest) next
      delta <- delta * leg_length / reach
      # The segment, including its interior, must stay above the next lane.
      along <- max(0, min(1, -sum(bend * delta) / sum(delta^2)))
      if (sqrt(sum((bend + along * delta)^2)) < lower_radius) next
      path <- ggchord_leader_polyline_segments(rbind(root, bend, bend + delta))
      if (ggchord_inner_leader_hits(path, ink) || ggchord_inner_leaders_cross(path, barriers)) next
      best <- path
      shortest <- depth + leg_length
    }
  }
  best
}

# Gap feedback has already selected the body plan. Only a surviving crossing
# on an automatic two-piece inner callout can change the final drawn route.
ggchord_finish_inner_bends <- function(plot, layout) {
  registry <- layout$layer_geometry
  if (!isTRUE(layout$circular) || !NROW(layout$annotation_positions)) return(layout)
  candidates <- lapply(registry, function(g) {
    d <- g$domain_label
    touched <- d$request_id[d$.component %in% "leader" & d$.leader_policy %in% "auto" &
      d$annotation_side %in% "inner" & d$.leader_crosses_text %in% TRUE]
    counts <- table(touched)
    names(counts[counts == 2L])
  })
  if (!any(lengths(candidates))) return(layout)
  metric <- ggchord_annotation_metric(layout) * 25.4
  if (abs(diff(metric)) / max(metric) >= .01) return(layout)
  hard <- ggchord_label_hard_resources(plot, layout, metric)
  ink <- ggchord_annotation_text_obstacles(registry, layout,
    scale = metric, painted = TRUE, clear_axis = TRUE)
  positions <- layout$annotation_positions
  policy <- ggchord_annotation_policy(plot)
  center <- vapply(positions$source_anchor, function(x) identical(x$anchor, "center"), logical(1))
  center_ink <- which(ink$text_object %in% positions$request_id[center])
  if (length(center_ink)) ink[center_ink, ] <- ggchord_label_reading_box(
    ink[center_ink, , drop = FALSE], policy$center_padding / 25.4)
  center_radius <- if (is.null(policy$center_radius)) 0 else
    (policy$center_radius + policy$center_padding) / 25.4
  corridors <- ggchord_label_owner_corridors(plot, layout)
  edges <- lapply(hard$polygons, function(p) {
    xy <- as.matrix(p[c("x", "y")])
    ggchord_leader_polyline_segments(rbind(xy, xy[1L, , drop = FALSE]))
  })
  brackets <- lapply(registry, function(g) {
    d <- g$domain_label
    ggchord_annotation_segments(d[d$.component %in% "repeat_bracket", , drop = FALSE], metric)
  })
  fixed <- ggchord_rbind_fill(c(list(hard$backbones), edges, brackets))
  changed <- character()
  for (id in names(candidates)) for (key in candidates[[id]]) {
    d <- registry[[id]]$domain_label
    rows <- which(d$request_id == key)
    at <- rows[d$.component[rows] %in% "leader"]
    text <- rows[d$.component[rows] %in% "text"]
    i <- match(key, positions$request_id)
    if (length(at) != 2L || length(text) != 1L || is.na(i) ||
        any(d$.component[rows] %in% "repeat_bracket")) next
    reference <- layout$sequence_reference$refs[[positions$display_instance[i]]]
    if (is.null(reference) || !isTRUE(reference$circle) || !ggchord_closed_reference(reference)) next
    own <- ink[ink$text_object %in% key, , drop = FALSE]
    line <- ggchord_annotation_segments(d[at, , drop = FALSE], metric)
    if (!NROW(own) || !ggchord_inner_leader_hits(line, ink[!ink$text_object %in% key, , drop = FALSE])) next
    leaders <- ggchord_annotation_leader_segments(registry)
    keep <- !(leaders$owner == id & leaders$component == "domain_label" & leaders$source == d$source_row[text])
    barriers <- ggchord_rbind_fill(list(fixed, data.frame(x0 = leaders$x1[keep] / metric[1L],
      y0 = leaders$y1[keep] / metric[2L], x1 = leaders$x2[keep] / metric[1L],
      y1 = leaders$y2[keep] / metric[2L])))
    bounds <- corridors[[positions$placement_unit_id[i]]]
    lower_radius <- max(center_radius, bounds[1L] / min(metric), na.rm = TRUE)
    better <- ggchord_clear_inner_bend(line, own, ink, barriers, lower_radius, d$.label_glyphs[[text]])
    if (is.null(better)) next
    d$x[at] <- better$x0 * metric[1L]; d$y[at] <- better$y0 * metric[2L]
    d$xend[at] <- better$x1 * metric[1L]; d$yend[at] <- better$y1 * metric[2L]
    d$.leader_crosses_text[at] <- FALSE
    d$.leader_crosses_backbone[at] <- FALSE
    if (!"leader_route_status" %in% names(d)) d$leader_route_status <- NA_character_
    d$leader_route_status[rows] <- positions$leader_route_status[i] <- "text_detour"
    fields <- names(d$.label_leaders[[text]])
    d$.label_leaders[rows] <- rep(list(d[at, fields, drop = FALSE]), length(rows))
    registry[[id]]$domain_label <- d
    changed <- c(changed, positions$placement_unit_id[i])
  }
  layout$layer_geometry <- registry
  layout$annotation_positions <- positions
  if (length(changed) && NROW(layout$plasmid_gap_feedback)) {
    remaining <- unlist(lapply(registry, function(g) {
      d <- g$domain_label
      d$request_id[d$.component %in% "leader" & d$.leader_crosses_text %in% TRUE]
    }), use.names = FALSE)
    cleared <- setdiff(changed, positions$placement_unit_id[positions$request_id %in% remaining])
    f <- layout$plasmid_gap_feedback
    layout$plasmid_gap_feedback <- f[!(f$crossed & f$placement_unit_id %in% cleared), , drop = FALSE]
  }
  layout
}
