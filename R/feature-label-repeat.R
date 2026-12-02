# Display-only grouping. Biological rows and feature geometry stay independent.
ggchord_prepare_repeat_labels <- function(gl, polygons, units_per_inch) {
  if (".repeat_angles" %in% names(gl)) return(gl)
  if (!"label_repeat" %in% names(gl) || !any(gl$label_repeat %in% "bracket")) return(gl)
  gl$source_rows <- I(lapply(gl$source_row, function(x) as.integer(x)))
  gl$repeat_count <- 1L
  gl$.repeat_angles <- I(rep(list(numeric()), nrow(gl)))
  gl$.repeat_radius <- NA_real_
  eligible <- gl$label_repeat %in% "bracket" & !is.na(gl$text) & nzchar(gl$text)
  angle <- atan2(gl$anchor_y, gl$anchor_x)
  spans <- ((gl$interval_end-gl$interval_start) %% gl$sequence_length) /
    gl$sequence_length * 2*pi
  key <- paste(gl$text, gl$repeat_type, gl$repeat_direction,
    gl$feature_label_fill, gl$family, gl$fontface, sep="\r")
  runs <- ggchord_repeat_runs(angle, spans, key, eligible, paste(gl$accver, gl$lane, sep = "\r"))
  for (members in runs) {
    extent <- ggchord_repeat_extent(angle[members], spans[members])
    representative <- members[1L]
    radius <- vapply(members,function(i) {
      own<-polygons[polygons$source_row %in% gl$source_row[i] &
        polygons$.component %in% "polygon",,drop=FALSE]
      if(nrow(own)) min(sqrt(own$x^2+own$y^2)) else
        sqrt(gl$anchor_x[i]^2+gl$anchor_y[i]^2)
    },numeric(1))
    bracket_radius <- min(radius)-.3*units_per_inch/25.4
    centre <- mean(extent)
    gl$source_rows[[representative]] <- gl$source_row[members]
    gl$repeat_count[representative] <- length(members)
    gl$.repeat_angles[[representative]] <- extent
    gl$.repeat_radius[representative] <- bracket_radius
    gl$anchor_x[representative] <- bracket_radius*cos(centre)
    gl$anchor_y[representative] <- bracket_radius*sin(centre)
    gl$text[representative] <- paste0(gl$text[representative]," \u00d7 ",length(members))
    gl$feature_label_inside[members] <- FALSE
    gl$text[members[-1L]] <- NA_character_
    gl$repeat_count[members[-1L]] <- 0L
  }
  gl
}

ggchord_repeat_bracket_geometry <- function(text) {
  if (!nrow(text) || !"repeat_count" %in% names(text)) return(data.frame())
  rows <- which(text$repeat_count>1L & !is.na(text$label) & nzchar(text$label))
  paths <- list()
  for(i in rows) {
    angle <- text$.repeat_angles[[i]]; radius <- text$.repeat_radius[i]
    if(length(angle)!=2L || !is.finite(radius)) next
    # A curved range bracket, distinct from the label's simple leader.
    tick <- min(.012, radius*.02)
    arc <- seq(angle[1L],angle[2L],length.out=48L)
    angles <- c(angle[1L],arc,angle[2L])
    radii <- c(radius+tick,rep(radius,length(arc)),radius+tick)
    d <- text[rep(i,length(angles)),,drop=FALSE]
    d$x <- radii*cos(angles); d$y <- radii*sin(angles)
    d$xend <- NA_real_;d$yend <- NA_real_
    d$label <- NA_character_;d$.component <- "repeat_bracket"
    d$group <- -abs(text$group[i]);d$alpha<-1;d$linetype<-"solid"
    paths[[length(paths)+1L]]<-d
  }
  ggchord_rbind_fill(paths) %||% data.frame()
}

# Cut at the largest circular gap before testing neighbouring source intervals.
# Nonmatching and unlabelled intervals break a run on the same feature lane.
ggchord_repeat_runs <- function(angle, span, key, eligible, band) {
  result <- list()
  for (indices in split(seq_along(angle), band)) {
    angles <- angle[indices] %% (2 * pi)
    ord <- order(angles)
    angles <- angles[ord]
    last <- which.max(diff(c(angles, angles[1L] + 2 * pi)))
    circle <- c(tail(ord, length(ord) - last), head(ord, last))
    indices <- indices[circle]
    angles <- angle[indices] %% (2 * pi)
    angles <- angles + 2 * pi * cumsum(c(0, diff(angles) < 0))
    first <- 1L
    for (k in seq_along(indices)[-1L]) {
      pair <- indices[c(k - 1L, k)]
      width <- span[pair]
      step <- angles[k] - angles[k - 1L]
      if (all(eligible[pair]) && isTRUE(key[pair[1L]] == key[pair[2L]]) &&
          all(width > 0 & width < .25) && step >= sum(width) / 2 &&
          step <= 3 * max(width, .02) && angles[k] - angles[first] < pi / 2) next
      if (k - first > 1L) result[[length(result) + 1L]] <- indices[first:(k - 1L)]
      first <- k
    }
    if (length(indices) > first) result[[length(result) + 1L]] <- indices[first:length(indices)]
  }
  result
}

ggchord_repeat_extent <- function(angle, span) {
  origin <- angle[1L]
  local <- origin + atan2(sin(angle - origin), cos(angle - origin))
  range(local - span / 2, local + span / 2)
}

ggchord_collect_feature_labels <- function(requests, input, target, geometry, layout, layer, plot) {
  if (!length(requests) || !identical(layer$ggchord_params$repeats, "collect")) return(requests)
  if (isTRUE(requests[[1L]]$parse)) return(requests)
  if (is.null(target) || !isTRUE(layout$circular) || requests[[1L]]$kind != "feature" ||
      !all(vapply(requests, function(r) any(r$regions %in% c("inside", "outside")), logical(1))))
    ggchord_stop("repeats = 'collect' requires bound circular interval labels with an inside or outside region")
  # Group by display instance and occupied physical lane. Include unlabelled
  # target intervals when checking adjacency, including labels from another layer.
  shape <- geometry[geometry$.component %in% c("polygon", "point", "interval_extent"), , drop = FALSE]
  owners <- shape[!duplicated(shape$source_row), , drop = FALSE]
  if (!nrow(owners)) return(requests)
  len <- unname(layout$sequence_reference$lens[owners$accver])
  distance <- (owners$end - owners$start) %% len
  angle <- 2 * pi * (owners$start + distance / 2) / len
  # A one-position interval still occupies one residue on the circle.
  span <- pmax(distance, 1) * 2 * pi / len
  matched <- vapply(requests, function(r) r$matched[1L], integer(1))
  at <- match(owners$source_row, matched)
  unique_match <- !owners$source_row %in% matched[duplicated(matched)]
  closed <- vapply(layout$sequence_reference$refs, ggchord_closed_reference, logical(1))
  # Joined intervals need their own visible anchors; only single intervals
  # participate in a collective range.
  if (is.null(owners$segments)) eligible <- !is.na(at) & unique_match & closed[owners$accver]
  else eligible <- !is.na(at) & unique_match & closed[owners$accver] &
    vapply(owners$segments, function(x) NROW(x) <= 1L, logical(1))
  req <- ggchord_rbind_fill(lapply(requests, `[[`, "row"))
  keys <- c(as.list(req[c("label", "size", "angle", "hjust", "vjust", "fontface", "family", "lineheight")]),
    list(priority = vapply(requests, `[[`, numeric(1), "priority")))
  visual <- layer$ggchord_input_mapping
  if (isTRUE(layer$inherit.aes))
    for (name in setdiff(names(plot$mapping), names(visual))) visual[[name]] <- plot$mapping[[name]]
  for (name in intersect(names(visual), c("colour", "fill", "alpha", "group"))) {
    mapping <- ggchord_start_mapping(visual[[name]])
    if (is.null(mapping)) return(requests)
    value <- ggchord_eval_input_mapping(name, mapping, input, "Collective label style")
    keys[[name]] <- rep_len(value, nrow(input))[req$source_row]
  }
  key <- do.call(ggchord_annotation_key, keys)[at]
  key <- ggchord_annotation_key(key, owners$biological_strand, owners$type %||% "", owners$feature_fill_explicit)
  band <- ggchord_annotation_key(owners$accver, owners$normal_offset)
  runs <- ggchord_repeat_runs(angle, span, key, eligible, band)
  remove <- integer()
  metrics <- ggchord_annotation_metric(layout) * 25.4
  for (run in runs) {
    group <- at[run]
    members <- requests[group]
    mid <- ceiling(length(group) / 2)
    r <- members[[mid]]
    display <- do.call(rbind, lapply(members, `[[`, "display"))
    angles <- atan2(display[, 2L], display[, 1L])
    extent <- ggchord_repeat_extent(angles, span[run])
    pieces <- shape[shape$source_row %in% owners$source_row[run], , drop = FALSE]
    radius <- sqrt((pieces$x / metrics[1L])^2 + (pieces$y / metrics[2L])^2)
    r$collective <- list(members = members, angles = angles, extent = extent,
      edges = range(radius), angle = angles[mid])
    r$row$label <- paste0(r$row$label, " \u00d7 ", length(group))
    r$regions <- intersect(r$regions, c("inside", "outside"))
    requests[[group[mid]]] <- r
    remove <- c(remove, group[-mid])
  }
  if (length(remove)) requests[-remove] else requests
}

# A narrow bracket follows the edge facing the group label, with one tick
# per source interval. Its leader begins on the bracket at a real member.
ggchord_collective_radius <- function(group, region) {
  if (region == "outside") group$edges[2L] + .75 / 25.4 else group$edges[1L] - .75 / 25.4
}

ggchord_collective_bracket <- function(request, row, metrics, region) {
  group <- request$collective
  radius <- ggchord_collective_radius(group, region)
  if (radius <= 0) return(NULL)
  edge <- radius + (if (region == "outside") -.45 else .45) / 25.4
  arc <- seq(group$extent[1L], group$extent[2L], length.out = max(3L, ceiling(diff(group$extent) / .04)))
  member_angles <- mean(group$extent) +
    atan2(sin(group$angles - mean(group$extent)), cos(group$angles - mean(group$extent)))
  arc <- sort(unique(c(arc, member_angles)))
  a <- c(head(arc, -1L), group$angles)
  b <- c(tail(arc, -1L), group$angles)
  r <- c(rep(radius, length(arc)-1L), rep(edge, length(group$angles)))
  d <- row[rep(1L, length(a)), , drop = FALSE]
  d$x <- cos(a) * radius * metrics[1L]
  d$y <- sin(a) * radius * metrics[2L]
  d$xend <- cos(b) * r * metrics[1L]
  d$yend <- sin(b) * r * metrics[2L]
  d$.component <- "repeat_bracket"
  d
}

ggchord_collective_blocked <- function(line, resources) {
  if (!NROW(line) || ggchord_inner_leader_hits(line, resources$static_boxes) ||
      ggchord_inner_leaders_cross(line, resources$backbones)) return(TRUE)
  # Test a narrow stroke around every arc segment and member tick.
  stroke <- .12 / 25.4
  bounds <- c(range(line$x0, line$x1), range(line$y0, line$y1)) + stroke * c(-1, 1, -1, 1)
  b <- resources$polygon_bounds
  near <- which(b$xmin <= bounds[2L] & b$xmax >= bounds[1L] &
    b$ymin <= bounds[4L] & b$ymax >= bounds[3L])
  if (!length(near)) return(FALSE)
  strokes <- lapply(seq_len(nrow(line)), function(i) list(
    xy = rbind(c(line$x0[i], line$y0[i]), c(line$x1[i], line$y1[i])),
    closed = FALSE, stroke = stroke))
  bodies <- lapply(resources$polygons[near], function(p) list(
    xy = as.matrix(p[c("x", "y")]), closed = TRUE, stroke = 0))
  ggchord_body_footprints_overlap(ggchord_body_footprint(strokes, c(1, 1)),
    ggchord_body_footprint(bodies, c(1, 1)))
}

# Protect the available bracket sides before placing any text. If neither
# fits, the solver receives the original independent member requests.
ggchord_reserve_collectives <- function(requests, resources, corridors) {
  selected <- list()
  for (r in requests) {
    if (!is.null(r$collective)) {
      sides <- r$regions
      unit <- r$record$placement_unit_id
      if (!is.na(unit) && !is.null(corridors[[unit]]) && sides[1L] == "inside")
        sides <- "inside"
      paths <- lapply(sides, function(region) {
        d <- ggchord_collective_bracket(r, r$row, resources$metrics, region)
        ggchord_annotation_segments(d, resources$metrics)
      })
      clear <- !vapply(paths, ggchord_collective_blocked, logical(1), resources = resources)
      if (!any(clear)) {
        selected <- c(selected, r$collective$members)
        next
      }
      r$regions <- sides[clear]
      r$record$candidate_regions <- list(r$regions)
      line <- ggchord_rbind_fill(paths[clear])
      resources$backbones <- ggchord_rbind_fill(list(resources$backbones, line))
      resources$brackets <- ggchord_rbind_fill(list(resources$brackets, line))
    }
    selected[[length(selected) + 1L]] <- r
  }
  list(requests = selected, resources = resources)
}
