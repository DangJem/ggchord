# Sequence display translations and direction evidence belong to the linear
# coordinate strategy. Biological positions remain in the source tables.

ggchord_validate_interval_scale <- function(interval_scale,
    caller = "layout_sequences(interval_scale)") {
  if (is.null(interval_scale)) return(NULL)
  if (!is.data.frame(interval_scale) || !nrow(interval_scale))
    ggchord_stop(caller, ": supply a nonempty data.frame with start, end and scale")
  ggchord_require_columns(interval_scale, c("start", "end", "scale"), caller)
  out <- as.data.frame(interval_scale, stringsAsFactors = FALSE)
  for (col in c("start", "end", "scale")) {
    if (!is.numeric(out[[col]]) || any(!is.finite(out[[col]])))
      ggchord_stop(caller, ": ", col, " must contain finite numbers")
  }
  if (any(out$scale <= 0))
    ggchord_stop(caller, ": scale must be strictly positive (> 0)")
  if (any(out$start > out$end))
    ggchord_stop(caller, ": start must not exceed end")
  if ("seq_id" %in% names(out)) {
    out$seq_id <- as.character(out$seq_id)
    if (any(!is.na(out$seq_id) & !nzchar(trimws(out$seq_id))))
      ggchord_stop(caller, ": seq_id must be nonempty or NA (for all sequences)")
  }
  out
}

ggchord_validate_piecewise_rows <- function(rows, id, L, is_pt,
    origin = if (is_pt) 0 else 1, caller = "layout_sequences(interval_scale)") {
  if (!nrow(rows)) return(list(lo = numeric(), hi = numeric(), sc = numeric()))
  if (!is_pt && any(rows$start < 1 | rows$end > L |
      rows$start != trunc(rows$start) | rows$end != trunc(rows$end)))
    ggchord_stop(caller, ": cell-domain start/end must be integers within 1..", L, " for ", id)
  if (is_pt && any(rows$start < origin | rows$end > origin + L))
    ggchord_stop(caller, ": point-domain start/end must be within ", origin, "..", origin + L, " for ", id)
  if (is_pt && any(rows$start >= rows$end))
    ggchord_stop(caller, ": point-domain interval_scale requires start < end for ", id)
  lo <- if (is_pt) rows$start - origin else rows$start - 1
  hi <- if (is_pt) rows$end - origin else rows$end
  ord <- order(lo, hi)
  lo <- lo[ord]; hi <- hi[ord]; sc <- rows$scale[ord]
  if (length(lo) > 1L && any(hi[-length(hi)] > lo[-1L]))
    ggchord_stop(caller, ": intervals must not overlap on ", id)
  list(lo = lo, hi = hi, sc = sc)
}

# Compose source-space interval_scale with display windows into window-local
# coordinates. Validates all declared intervals against complete source
# references before clipping to each displayed window.
ggchord_clip_interval_scale <- function(interval_scale, instances, source_seqs,
    caller = "layout_sequences(interval_scale)") {
  if (is.null(interval_scale) || is.null(instances) || !"window_start" %in% names(instances)) {
    return(interval_scale)
  }
  source_ids <- as.character(source_seqs$seq_id)
  source_lens <- setNames(as.numeric(source_seqs$length), source_ids)
  source_doms <- ggchord_domain_types(source_seqs, caller)
  source_starts <- setNames(ggchord_domain_start(source_ids, source_seqs), source_ids)
  has_seq <- "seq_id" %in% names(interval_scale)
  if (has_seq) {
    unknown <- setdiff(unique(stats::na.omit(interval_scale$seq_id)), source_ids)
    if (length(unknown))
      ggchord_stop(caller, ": unknown seq_id: ", paste(unknown, collapse = ", "))
  }
  # Validate every referenced source sequence in full source coordinates once.
  validate_ids <- if (has_seq) {
    if (anyNA(interval_scale$seq_id)) source_ids else unique(interval_scale$seq_id)
  } else unique(as.character(instances$seq_id))
  for (sid in validate_ids) {
    rows <- if (has_seq) {
      interval_scale[is.na(interval_scale$seq_id) | interval_scale$seq_id == sid, , drop = FALSE]
    } else interval_scale
    is_pt_s <- ggchord_is_point_domain(unname(source_doms[[sid]]))
    ggchord_validate_piecewise_rows(rows, sid, unname(source_lens[[sid]]),
      is_pt_s, origin = unname(source_starts[[sid]]), caller = caller)
  }
  pieces <- vector("list", nrow(instances))
  n_out <- 0L
  for (k in seq_len(nrow(instances))) {
    sid <- as.character(instances$seq_id[k])
    key <- as.character(instances$key[k])
    w_lo <- instances$window_start[k]
    w_hi <- instances$window_end[k]
    is_pt <- ggchord_is_point_domain(unname(source_doms[[sid]]))
    rows <- if (has_seq) {
      interval_scale[is.na(interval_scale$seq_id) | interval_scale$seq_id == sid, , drop = FALSE]
    } else interval_scale
    if (!nrow(rows)) next
    clip_lo <- pmax(rows$start, w_lo)
    clip_hi <- pmin(rows$end, w_hi)
    keep <- if (is_pt) clip_hi > clip_lo else clip_hi >= clip_lo
    if (!any(keep)) next
    shift <- if (is_pt) 0 else 1
    n_out <- n_out + 1L
    pieces[[n_out]] <- data.frame(
      seq_id = rep.int(key, sum(keep)),
      start = clip_lo[keep] - w_lo + shift,
      end = clip_hi[keep] - w_lo + shift,
      scale = rows$scale[keep],
      stringsAsFactors = FALSE
    )
  }
  if (n_out == 0L) {
    return(data.frame(seq_id = character(), start = numeric(), end = numeric(),
      scale = numeric(), stringsAsFactors = FALSE))
  }
  do.call(rbind, pieces[seq_len(n_out)])
}

ggchord_build_piecewise_map <- function(interval_scale, seqs, lens, domain_type = NULL) {
  if (is.null(interval_scale)) return(NULL)
  caller <- "layout_sequences(interval_scale)"
  has_seq <- "seq_id" %in% names(interval_scale)
  if (has_seq) {
    unknown <- setdiff(unique(stats::na.omit(interval_scale$seq_id)), seqs)
    if (length(unknown))
      ggchord_stop(caller, ": unknown seq_id: ", paste(unknown, collapse = ", "))
  }
  maps <- vector("list", length(seqs))
  names(maps) <- seqs
  nonuniform <- FALSE
  for (id in seqs) {
    L <- unname(lens[[id]])
    is_pt <- ggchord_cell_width(id, domain_type) == 0
    rows <- if (has_seq) {
      interval_scale[is.na(interval_scale$seq_id) | interval_scale$seq_id == id, , drop = FALSE]
    } else interval_scale
    if (!nrow(rows)) {
      maps[[id]] <- list(u = c(0, L), d = c(0, L), slopes = 1, display_len = L, uniform = TRUE)
      next
    }
    valid <- ggchord_validate_piecewise_rows(rows, id, L, is_pt, caller = caller)
    lo <- valid$lo; hi <- valid$hi; sc <- valid$sc
    max_seg <- 2L * length(lo) + 1L
    u_pts <- numeric(max_seg + 1L)
    slopes <- numeric(max_seg)
    seg_n <- 0L
    cursor <- 0
    for (k in seq_along(lo)) {
      if (lo[k] > cursor) {
        seg_n <- seg_n + 1L
        u_pts[seg_n] <- cursor
        slopes[seg_n] <- 1
      }
      seg_n <- seg_n + 1L
      u_pts[seg_n] <- lo[k]
      slopes[seg_n] <- sc[k]
      cursor <- hi[k]
    }
    if (cursor < L) {
      seg_n <- seg_n + 1L
      u_pts[seg_n] <- cursor
      slopes[seg_n] <- 1
    }
    u_pts[seg_n + 1L] <- L
    u_pts <- u_pts[seq_len(seg_n + 1L)]
    slopes <- slopes[seq_len(seg_n)]
    d_pts <- c(0, cumsum(diff(u_pts) * slopes))
    if (any(!is.finite(d_pts)) || any(diff(d_pts) <= 0)) {
      ggchord_stop(caller, ": extreme scaling factor collapses adjacent piecewise knots on ", id,
        ", violating strict monotonicity and invertibility")
    }
    disp_len <- d_pts[seg_n + 1L]
    is_unif <- all(abs(slopes - slopes[1L]) <= 1e-12)
    if (!is_unif) nonuniform <- TRUE
    maps[[id]] <- list(u = u_pts, d = d_pts, slopes = slopes, display_len = disp_len, uniform = is_unif)
  }
  attr(maps, "nonuniform") <- nonuniform
  maps
}

ggchord_piecewise_map <- function(pos, id, piecewise) {
  if (is.null(piecewise) || !length(pos)) return(pos)
  if (length(id) == 1L) {
    m <- piecewise[[as.character(id)]]
    if (is.null(m)) return(pos)
    K <- length(m$slopes)
    idx <- pmax(1L, pmin(K, findInterval(pos, m$u, rightmost.closed = TRUE)))
    return(m$d[idx] + m$slopes[idx] * (pos - m$u[idx]))
  }
  n <- length(pos)
  ids <- rep_len(as.character(id), n)
  out <- numeric(n)
  for (key in unique(ids)) {
    at <- which(ids == key)
    m <- piecewise[[key]]
    if (is.null(m)) {
      out[at] <- pos[at]
      next
    }
    u <- pos[at]
    K <- length(m$slopes)
    idx <- pmax(1L, pmin(K, findInterval(u, m$u, rightmost.closed = TRUE)))
    out[at] <- m$d[idx] + m$slopes[idx] * (u - m$u[idx])
  }
  out
}

# Closed-form inverse of ggchord_piecewise_map(): maps display coordinate d
# back to local source coordinate u in O(log K) via binary search on m$d.
ggchord_piecewise_inverse <- function(d, id, piecewise) {
  if (is.null(piecewise) || !length(d)) return(d)
  if (length(id) == 1L) {
    m <- piecewise[[as.character(id)]]
    if (is.null(m)) return(d)
    K <- length(m$slopes)
    idx <- pmax(1L, pmin(K, findInterval(d, m$d, rightmost.closed = TRUE)))
    return(m$u[idx] + (d - m$d[idx]) / m$slopes[idx])
  }
  n <- length(d)
  ids <- rep_len(as.character(id), n)
  out <- numeric(n)
  for (key in unique(ids)) {
    at <- which(ids == key)
    m <- piecewise[[key]]
    if (is.null(m)) {
      out[at] <- d[at]
      next
    }
    dk <- d[at]
    K <- length(m$slopes)
    idx <- pmax(1L, pmin(K, findInterval(dk, m$d, rightmost.closed = TRUE)))
    out[at] <- m$u[idx] + (dk - m$d[idx]) / m$slopes[idx]
  }
  out
}

# Exact mathematical equivalence of two collinear 1D mappings in source
# coordinate space. Supports both nested/shared-origin domains and non-nested
# arbitrary-origin continuous domains (e.g. [-100, 100], [0, 300], [200, 400]):
# - On overlapping source spans [p_min, p_max], continuous piecewise-linear
#   functions agree everywhere iff they agree at every point of the union of
#   their knot sets (invariant to redundant knots or internal segmentation).
# - On disjoint / touching-only spans (p_max <= p_min), sharing one coordinate
#   ruler requires both mappings to be globally affine (uniform slope) with
#   identical affine continuation across their union [A, B].
ggchord_collinear_mappings_equivalent <- function(id_a, id_b, ref,
    origin_a = NULL, origin_b = NULL, tol = 1e-8) {
  if (identical(id_a, id_b)) return(TRUE)
  w <- ggchord_cell_width(id_a, ref)
  if (w != ggchord_cell_width(id_b, ref)) return(FALSE)
  if (!identical(unname(ref$orientation[id_a]), unname(ref$orientation[id_b]))) return(FALSE)
  L_a <- unname(ref$lens[id_a])
  L_b <- unname(ref$lens[id_b])
  if (!is.finite(L_a) || L_a <= 0 || !is.finite(L_b) || L_b <= 0) return(FALSE)
  # Boundary-space source origin (a_b = origin - w): local u in [0, L] maps to
  # continuous source boundary coordinate p = a_b + u in [a_b, a_b + L].
  orig_a <- if (!is.null(origin_a)) unname(origin_a) else ggchord_domain_start(id_a, ref)
  orig_b <- if (!is.null(origin_b)) unname(origin_b) else ggchord_domain_start(id_b, ref)
  a_b <- orig_a - w
  b_b <- orig_b - w
  p_min <- max(a_b, b_b)
  p_max <- min(a_b + L_a, b_b + L_b)
  pw <- ref$piecewise
  if (p_max > p_min) {
    ka <- if (!is.null(pw) && !is.null(pw[[id_a]])) a_b + pw[[id_a]]$u else numeric()
    kb <- if (!is.null(pw) && !is.null(pw[[id_b]])) b_b + pw[[id_b]]$u else numeric()
    knots <- c(p_min, p_max, ka[ka > p_min & ka < p_max], kb[kb > p_min & kb < p_max])
    if (length(knots) > 2L) knots <- sort(unique(knots))
    xa <- ggchord_collinear_x(knots - a_b, id_a, ref)
    xb <- ggchord_collinear_x(knots - b_b, id_b, ref)
    if (any(!is.finite(xa)) || any(!is.finite(xb))) return(FALSE)
    return(all(abs(xa - xb) <= tol * pmax(1, abs(xa), abs(xb))))
  }
  # Disjoint or single-point-touching domains: reject non-uniform piecewise maps
  # (no uniquely defined continuation across the unmapped gap) and verify exact
  # affine continuation across the full union [min(a_b, b_b), max(a_b + L_a, b_b + L_b)].
  if (!is.null(pw)) {
    if ((!is.null(pw[[id_a]]) && !isTRUE(pw[[id_a]]$uniform)) ||
        (!is.null(pw[[id_b]]) && !isTRUE(pw[[id_b]]$uniform))) {
      return(FALSE)
    }
  }
  ea <- ggchord_collinear_x(c(0, L_a), id_a, ref)
  eb <- ggchord_collinear_x(c(0, L_b), id_b, ref)
  if (any(!is.finite(ea)) || any(!is.finite(eb))) return(FALSE)
  sa <- (ea[2L] - ea[1L]) / L_a
  sb <- (eb[2L] - eb[1L]) / L_b
  u_lo <- min(a_b, b_b)
  u_hi <- max(a_b + L_a, b_b + L_b)
  pts <- c(u_lo, u_hi)
  xa <- ea[1L] + sa * (pts - a_b)
  xb <- eb[1L] + sb * (pts - b_b)
  all(abs(xa - xb) <= tol * pmax(1, abs(xa), abs(xb)))
}

ggchord_validate_collinear_anchor <- function(anchor) {
  if (is.null(anchor)) return(invisible(NULL))
  if (is.numeric(anchor) && !is.object(anchor)) {
    ids <- names(anchor)
    values <- anchor
    if (is.null(ids) || length(ids) != length(anchor)) ggchord_stop(
      "coord_collinear(): numeric anchor positions must be named by seq_id"
    )
  } else if (is.data.frame(anchor)) {
    if (!"seq_id" %in% names(anchor)) ggchord_stop(
      "coord_collinear(): anchor data must contain seq_id"
    )
    point_col <- intersect(c("pos", "position"), names(anchor))
    point <- length(point_col) > 0L
    interval <- all(c("start", "end") %in% names(anchor))
    if ((point && any(c("start", "end") %in% names(anchor))) ||
        (!point && !interval) || length(point_col) > 1L) {
      ggchord_stop(
        "coord_collinear(): anchor data must contain either pos/position or start/end, not both"
      )
    }
    cols <- if (point) point_col[1L] else c("start", "end")
    if (any(!vapply(anchor[cols], is.numeric, logical(1L)))) ggchord_stop(
      "coord_collinear(): anchor coordinates must be numeric"
    )
    ids <- as.character(anchor$seq_id)
    values <- unlist(anchor[cols], use.names = FALSE)
  } else ggchord_stop(
    "coord_collinear(): anchor must be a named numeric vector or a data frame"
  )
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    ggchord_stop("coord_collinear(): each anchor seq_id must be non-empty and unique")
  }
  if (any(!is.finite(values))) ggchord_stop(
    "coord_collinear(): anchor coordinates must be finite"
  )
  invisible(NULL)
}

ggchord_collinear_anchor_ranges <- function(anchor, seqs, lens, domain_type = NULL) {
  if (is.null(anchor)) return(data.frame(
    seq_id = seqs, start = 0, end = unname(lens[seqs]),
    is_point = FALSE, explicit = FALSE, stringsAsFactors = FALSE
  ))
  ggchord_validate_collinear_anchor(anchor)
  if (is.numeric(anchor)) {
    ranges <- data.frame(seq_id = names(anchor), start = as.numeric(anchor),
      end = as.numeric(anchor), is_point = TRUE, explicit = TRUE, stringsAsFactors = FALSE)
  } else {
    point_col <- intersect(c("pos", "position"), names(anchor))
    point <- length(point_col) > 0L
    ranges <- data.frame(seq_id = as.character(anchor$seq_id),
      start = if (point) anchor[[point_col[1L]]] else anchor$start,
      end = if (point) anchor[[point_col[1L]]] else anchor$end,
      is_point = point, explicit = TRUE, stringsAsFactors = FALSE)
  }
  missing <- setdiff(seqs, ranges$seq_id)
  if (length(missing)) ggchord_stop(
    "coord_collinear(): every displayed sequence needs one anchor; missing: ",
    paste(missing, collapse = ", ")
  )
  ranges <- ranges[match(seqs, ranges$seq_id), , drop = FALSE]
  rownames(ranges) <- NULL
  min_pos <- ggchord_domain_origin(seqs, domain_type)
  outside <- ranges$start < min_pos | ranges$end < min_pos |
    ranges$start > unname(lens[seqs]) | ranges$end > unname(lens[seqs])
  if (any(outside)) ggchord_stop(
    "coord_collinear(): anchor coordinates must be within their sequence; invalid: ",
    paste(seqs[outside], collapse = ", ")
  )
  ranges
}

ggchord_collinear_transform <- function(seqs, lens, orientation, coord,
    length_mode = "proportional", piecewise = NULL, domain_type = NULL,
    seq_groups = NULL) {
  if (!length(seqs) || anyNA(seqs) || anyDuplicated(seqs)) ggchord_stop(
    "coord_collinear(): displayed sequence IDs must be non-missing and unique"
  )
  lens <- lens[seqs]
  display_lens <- if (!is.null(piecewise)) {
    setNames(vapply(seqs, function(id) piecewise[[id]]$display_len, numeric(1)), seqs)
  } else lens
  orientation <- orientation[seqs]
  if (any(!is.finite(lens)) || any(lens <= 0) ||
      any(!is.finite(orientation)) || any(!orientation %in% c(-1, 1))) {
    ggchord_stop("coord_collinear(): sequence lengths and directions must be valid")
  }
  segmented <- NULL
  if (!is.null(coord$collinear_segments)) {
    segmented <- ggchord_segmented_transform(seqs, display_lens, coord, length_mode, seq_groups = seq_groups)
    if (is.null(coord$collinear_anchor)) return(segmented)
    if (anyDuplicated(segmented$table$row_index))
      ggchord_stop("layout_sequences(): anchor cannot align multiple windows sharing a display row")
    orientation <- segmented$orientation
  }
  diagnostics <- data.frame(seq_id = seqs, forward_support = 0,
    reverse_support = 0, confidence = NA_real_, status = "manual",
    orientation = unname(orientation), opposing_support = 0,
    stringsAsFactors = FALSE)
  ranges <- ggchord_collinear_anchor_ranges(coord$collinear_anchor, seqs, lens, domain_type)
  align <- coord$collinear_align %||% "left"
  fraction <- switch(align, left = 0, center = .5, right = 1)
  if (isTRUE(ranges$explicit[1L])) {
    if (isTRUE(ranges$is_point[1L])) {
      loc_start <- ggchord_project_pos(ranges$start, seqs, domain_type, "center")
      loc_end <- loc_start
    } else {
      proj <- ggchord_project_interval(ranges$start, ranges$end, seqs, domain_type)
      loc_start <- proj$start
      loc_end <- proj$end
    }
  } else {
    loc_start <- ranges$start
    loc_end <- ranges$end
  }
  mapped_start <- if (!is.null(piecewise)) {
    vapply(seq_along(seqs), function(i) ggchord_piecewise_map(loc_start[i], seqs[i], piecewise), numeric(1))
  } else loc_start
  mapped_end <- if (!is.null(piecewise)) {
    vapply(seq_along(seqs), function(i) ggchord_piecewise_map(loc_end[i], seqs[i], piecewise), numeric(1))
  } else loc_end
  # Left/right alignment is defined after reflection into display direction.
  displayed_start <- ifelse(orientation == 1, mapped_start, display_lens - mapped_start)
  displayed_end <- ifelse(orientation == 1, mapped_end, display_lens - mapped_end)
  low <- pmin(displayed_start, displayed_end)
  high <- pmax(displayed_start, displayed_end)
  anchor <- low + fraction * (high - low)
  scale <- if (identical(length_mode, "equal")) {
    2 / display_lens
  } else if (identical(length_mode, "group")) {
    if (is.null(seq_groups))
      ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by")
    g <- as.character(seq_groups[seqs])
    if (anyNA(g)) {
      base_ids <- sub("^(left|right):", "", seqs)
      g_base <- as.character(seq_groups[base_ids])
      g[is.na(g)] <- g_base[is.na(g)]
    }
    if (anyNA(g)) ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by for all displayed sequences")
    group_max <- setNames(vapply(unique(g), function(gid) max(display_lens[g == gid]), numeric(1)), unique(g))
    setNames(2 / unname(group_max[g]), seqs)
  } else {
    2 / max(display_lens)
  }
  offset <- setNames(-as.numeric(anchor) * scale, seqs)
  table <- data.frame(seq_id = seqs, orientation = unname(orientation),
    x_offset = unname(offset), units_per_position = scale,
    xmin = unname(offset), xmax = unname(offset + display_lens * scale),
    anchor_start = ranges$start, anchor_end = ranges$end,
    anchor_position = ifelse(orientation == 1, anchor, display_lens - anchor),
    anchor_x = 0, align = align, stringsAsFactors = FALSE)
  if (!is.null(segmented)) {
    # One path per row: use ordinary anchor geometry, retaining row identity,
    # segment diagnostics and the original truncation flags.
    segmented$table[names(table)] <- table
    segmented$offset <- offset
    return(segmented)
  }
  list(orientation = orientation, offset = offset, table = table,
    diagnostics = diagnostics)
}

ggchord_validate_display_segments <- function(segments) {
  caller <- "coord_collinear(segments = ...)"
  if (!is.data.frame(segments) || !nrow(segments)) ggchord_stop(caller, ": supply a nonempty table")
  ggchord_require_columns(segments, c("seq_id", "row_id", "orientation"), caller)
  ids <- ggchord_conversion_ids(segments$seq_id, caller)
  ggchord_conversion_ids(segments$row_id, caller)
  if (anyDuplicated(ids) || !is.numeric(segments$orientation) ||
      anyNA(segments$orientation) || any(!segments$orientation %in% c(1, -1)))
    ggchord_stop(caller, ": accessions must be unique and orientation must be 1 or -1")
  invisible(segments)
}

ggchord_segmented_transform <- function(seqs, lens, coord, length_mode = "proportional",
    seq_groups = NULL) {
  data <- coord$collinear_segments
  ggchord_validate_display_segments(data)
  if (any(!seqs %in% as.character(data$seq_id))) ggchord_stop(
    "coord_collinear(): segments must declare every displayed accession")
  # Row order follows the first occurrence in seq_order; within-row order is
  # the explicit segment table order, independently of source coordinates.
  row_id <- as.character(data$row_id[match(seqs, data$seq_id)])
  rows <- unique(row_id)
  data <- data[data$seq_id %in% seqs, , drop = FALSE]
  data$seq_id <- as.character(data$seq_id); data$row_id <- as.character(data$row_id)
  groups <- lapply(rows, function(row) data$seq_id[data$row_id == row])
  display_lens <- if (identical(length_mode, "equal")) setNames(rep(max(lens), length(lens)), names(lens)) else lens
  gap <- coord$collinear_segment_gap_mm * ggchord_layout_units_per_mm(
    if (identical(coord$collinear_seq_axis, "vertical")) 2L else 1L)
  counts <- lengths(groups) - 1L
  available_row <- 2 - counts * gap
  if (any(!is.finite(available_row)) || any(available_row <= 0))
    ggchord_stop("Display gaps leave no room for reference windows")
  lengths <- vapply(groups, function(ids) sum(display_lens[ids]), numeric(1))
  row_scales <- available_row / lengths
  if (any(!is.finite(row_scales)) || any(row_scales <= 0))
    ggchord_stop("Display gaps leave no room for reference windows")
  per_sequence_scale <- setNames(numeric(length(seqs)), seqs)
  if (identical(length_mode, "group")) {
    if (is.null(seq_groups))
      ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by")
    g <- as.character(seq_groups[seqs])
    if (anyNA(g)) {
      base_ids <- sub("^(left|right):", "", seqs)
      g_base <- as.character(seq_groups[base_ids])
      g[is.na(g)] <- g_base[is.na(g)]
    }
    if (anyNA(g))
      ggchord_stop("layout_sequences(): length_mode = 'group' requires group_by for all displayed sequences")
    names(g) <- seqs
    # Topology-aware group normalization: within each group, members share one
    # proportional scale; each row divides its drawable width equally across
    # distinct groups present on that row, and each group adopts the tightest
    # feasible scale across its rows so every row fits within width 2.
    ug <- unique(g)
    group_scales <- setNames(rep(Inf, length(ug)), ug)
    for (i in seq_along(groups)) {
      ids <- groups[[i]]
      row_g <- unique(g[ids])
      share <- available_row[i] / length(row_g)
      for (gid in row_g) {
        g_len <- sum(display_lens[ids[g[ids] == gid]])
        group_scales[[gid]] <- min(group_scales[[gid]], share / g_len)
      }
    }
    per_sequence_scale[seqs] <- unname(group_scales[g[seqs]]) * display_lens[seqs] / lens[seqs]
  } else {
    sc_all <- min(row_scales)
    per_sequence_scale[seqs] <- sc_all * display_lens[seqs] / lens[seqs]
  }
  fraction <- switch(coord$collinear_align, left = 0, center = .5, right = 1)
  offset <- setNames(numeric(length(seqs)), seqs)
  slot <- setNames(integer(length(seqs)), seqs)
  left_break <- right_break <- setNames(rep(FALSE, length(seqs)), seqs)
  gap_source_by_seq <- setNames(numeric(length(seqs)), seqs)
  for (i in seq_along(groups)) {
    ids <- groups[[i]]
    seg_w <- lens[ids] * per_sequence_scale[ids]
    tot_w <- sum(seg_w) + counts[i] * gap
    offset[ids] <- c(0, head(cumsum(seg_w + gap), -1L)) - tot_w * fraction
    gap_source_by_seq[ids] <- gap / per_sequence_scale[ids]
    slot[ids] <- seq_along(ids)
    if (length(ids) > 1L) {
      left_break[ids[-1L]] <- TRUE; right_break[head(ids, -1L)] <- TRUE
    }
  }
  gap_source <- unname(gap_source_by_seq[seqs])
  data <- data[match(seqs, data$seq_id), , drop = FALSE]
  orientation <- setNames(data$orientation, seqs)
  for (physical in c("left", "right")) {
    flag <- rep(FALSE, length(seqs))
    for (biological in c("left", "right")) {
      value <- data[[paste0(".truncated_", biological)]]
      if (is.null(value)) next
      if (!is.logical(value)) ggchord_stop("coord_collinear(): segment truncation flags must be logical")
      corresponding <- if (physical == biological) orientation == 1 else orientation == -1
      flag <- flag | (corresponding & !is.na(value) & value)
    }
    if (physical == "left") left_break <- left_break | flag else right_break <- right_break | flag
  }
  table <- data.frame(seq_id = seqs, orientation = unname(orientation),
    x_offset = unname(offset), units_per_position = unname(per_sequence_scale[seqs]),
    xmin = unname(offset), xmax = unname(offset + lens[seqs] * per_sequence_scale[seqs]),
    anchor_start = NA_real_, anchor_end = NA_real_, anchor_position = NA_real_,
    anchor_x = NA_real_, align = coord$collinear_align,
    row_id = row_id, row_index = match(row_id, rows), segment_index = unname(slot),
    break_left = unname(left_break), break_right = unname(right_break),
    gap_bp = gap_source, stringsAsFactors = FALSE)
  list(orientation = orientation, offset = offset, table = table,
    diagnostics = data.frame(seq_id = seqs, orientation = unname(orientation),
      status = "explicit_segment", stringsAsFactors = FALSE))
}
