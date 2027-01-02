# ==============================================================================
# Six-Layer 1D Coordinate Space Contract
# ==============================================================================
# 0. Raw source domain coordinate: p in [a, b]
#    - cell domain (w = 1): a = 1, b = L (1-based inclusive integer cells)
#    - point domain (w = 0): a in R (default 0), b = a + L (continuous real)
# 1. Local continuous boundary & anchor coordinate: u_loc in [0, L]
#    - Universal formula: u_loc = p - a + w * q,
#      where q in {0 (start), 0.5 (center), 1 (end)}
#    - Inverse: p = a + u_loc - w * q
#    - Ascending interval [s, e] -> [s - a, e - a + w], length = e - s + w
# 2. Window-local & display-instance coordinate: u_inst in [0, L_inst]
#    - Source domain, window domain, statistic domain, and future display-expand
#      domain are logically separate; statistics run on source coordinates while
#      window instances shift into [0, L_inst].
# 3. Piecewise display-axis coordinate: d in [0, L_disp]
#    - Strictly monotone bijection per display instance_id via
#      ggchord_piecewise_map() / ggchord_piecewise_inverse().
# 4. 1D layout coordinate (Collinear x, Circular/Chord/Spokes angle, Matrix axis)
# 5. 2D & device physical coordinate (bent backbone, panel NPC, mm)
# ==============================================================================

# Source cell numbers stay integral. Only the projection owns edge distances.
ggchord_location_type <- function(value, interval = FALSE, cuts = FALSE) {
  endpoints <- c("start", "end")
  if (is.null(value)) return(if (interval && !cuts) endpoints else
    rep("center", if (interval) 2L else 1L))
  if (!is.character(value) || !is.null(dim(value)) ||
      !length(value) %in% seq_len(if (interval) 2L else 1L) ||
      anyNA(value) || any(!value %in% c(endpoints, "center")))
    ggchord_stop("location_type must specify start, center or end for each endpoint")
  if (!is.null(names(value))) {
    if (!interval || length(value) != 2L || !setequal(names(value), endpoints))
      ggchord_stop("Named location_type requires exactly start and end")
    value <- unname(value[endpoints])
  }
  if (interval) rep_len(value, 2L) else value
}

ggchord_anchor_fraction <- function(type) {
  if (length(type) == 1L) {
    if (identical(type, "start")) return(0)
    if (identical(type, "end")) return(1)
    if (identical(type, "center")) return(0.5)
  }
  unname(c(start = 0, center = 0.5, end = 1)[type])
}

# Core 1D local coordinate conversion: u_loc = p - a + w * q
ggchord_local_pos <- function(pos, origin, width, anchor) {
  pos - origin + width * anchor
}

# Shared vectorized fast-path kernel for callers that already resolved integer
# reference/instance indices `idx` against a frame carrying `domain_start` and
# `cell_width`. Keeps all 1D source -> local coordinate math in R/address.R.
ggchord_project_pos_indexed <- function(pos, idx, domain_start, cell_width,
    location_type = "center", boundary = FALSE) {
  if (!length(pos)) return(numeric())
  if (isTRUE(boundary)) return(pos)
  q <- ggchord_anchor_fraction(location_type)
  ggchord_local_pos(pos, domain_start[idx], cell_width[idx], q)
}

ggchord_cell_edge <- function(cell, type, continuous = FALSE) {
  if (!length(cell)) return(numeric())
  q <- ggchord_anchor_fraction(type)
  if (length(continuous) == 1L) {
    if (isTRUE(continuous)) return(cell)
    return(ggchord_local_pos(cell, 1, 1, q))
  }
  w <- ifelse(rep_len(as.logical(continuous), length(cell)), 0, 1)
  ggchord_local_pos(cell, w, w, q)
}

# Unified vectorized domain resolution helpers (single source of truth for
# cell_width w in {0, 1} and native domain start a).
ggchord_cell_width <- function(seq_id, ref) {
  n <- length(seq_id)
  if (!n) return(numeric())
  if (is.null(ref)) return(rep.int(1, n))
  ids <- as.character(seq_id)
  if (is.numeric(ref) && !is.null(names(ref))) {
    w <- unname(ref[ids])
    w[is.na(w)] <- 1
    return(w)
  }
  if (is.character(ref) && !is.null(names(ref))) {
    dt <- unname(ref[ids])
    return(ifelse(!is.na(dt) & dt == "point", 0, 1))
  }
  if (is.data.frame(ref)) {
    if (!"domain_type" %in% names(ref)) return(rep.int(1, n))
    at <- match(ids, as.character(ref$seq_id))
    dt <- ref$domain_type[at]
    return(ifelse(!is.na(dt) & as.character(dt) == "point", 0, 1))
  }
  if (is.list(ref)) {
    if (!is.null(ref$sequence_reference)) return(ggchord_cell_width(ids, ref$sequence_reference))
    if (!is.null(ref$cell_width)) return(ggchord_cell_width(ids, ref$cell_width))
    if (!is.null(ref$domain_type)) return(ggchord_cell_width(ids, ref$domain_type))
  }
  rep.int(1, n)
}

# Internal fast extractor: returns explicit domain_start vector only when ref
# actually carries one, otherwise NULL in O(1) with zero allocation.
ggchord_custom_domain_start <- function(seq_id, ref) {
  if (is.null(ref) || is.character(ref) || is.numeric(ref)) return(NULL)
  if (is.data.frame(ref)) {
    col <- if (".domain_start" %in% names(ref)) ".domain_start" else
      if ("start" %in% names(ref) && "length" %in% names(ref)) "start" else NULL
    if (is.null(col)) return(NULL)
    return(as.numeric(ref[[col]][match(as.character(seq_id), as.character(ref$seq_id))]))
  }
  if (is.list(ref)) {
    if (!is.null(ref$sequence_reference)) return(ggchord_custom_domain_start(seq_id, ref$sequence_reference))
    ds <- ref$domain_start
    if (!is.null(ds) && is.numeric(ds) && !is.null(names(ds))) {
      return(unname(ds[as.character(seq_id)]))
    }
  }
  NULL
}

# Native domain start coordinate a (default: 1 for cell, 0 for point; or explicit
# start for arbitrary-origin continuous point domains).
ggchord_domain_start <- function(seq_id, ref) {
  n <- length(seq_id)
  if (!n) return(numeric())
  default_a <- ggchord_cell_width(seq_id, ref)
  custom <- ggchord_custom_domain_start(seq_id, ref)
  if (is.null(custom)) return(default_a)
  ifelse(is.finite(custom), custom, default_a)
}

ggchord_domain_end <- function(seq_id, ref) {
  n <- length(seq_id)
  if (!n) return(numeric())
  w <- ggchord_cell_width(seq_id, ref)
  custom <- ggchord_custom_domain_start(seq_id, ref)
  a <- if (is.null(custom)) w else ifelse(is.finite(custom), custom, w)
  ids <- as.character(seq_id)
  lens <- if (is.data.frame(ref) && "length" %in% names(ref)) {
    as.numeric(ref$length[match(ids, as.character(ref$seq_id))])
  } else if (is.list(ref) && !is.null(ref$lens)) {
    unname(as.numeric(ref$lens[ids]))
  } else if (is.list(ref) && !is.null(ref$sequence_reference$lens)) {
    unname(as.numeric(ref$sequence_reference$lens[ids]))
  } else rep(NA_real_, n)
  a + lens - w
}

# Local normalized coordinate origin (1 for cell, 0 for point).
ggchord_local_origin <- function(seq_id, ref) {
  ggchord_cell_width(seq_id, ref)
}

ggchord_domain_origin <- function(seq_id, ref) {
  ggchord_domain_start(seq_id, ref)
}

ggchord_project_pos <- function(pos, seq_id, ref, location_type = "center", boundary = FALSE) {
  if (!length(pos)) return(pos)
  w <- ggchord_cell_width(seq_id, ref)
  custom <- ggchord_custom_domain_start(seq_id, ref)
  if (isTRUE(boundary)) {
    if (is.null(custom)) return(pos)
    a <- ifelse(is.finite(custom), custom, w)
    return(if (all(w == 1)) pos else pos - ifelse(w == 0, a, 0))
  }
  q <- ggchord_anchor_fraction(location_type)
  if (is.null(custom)) {
    if (q == 1) return(pos)
    return(pos - w * (1 - q))
  }
  a <- ifelse(is.finite(custom), custom, w)
  ggchord_local_pos(pos, a, w, q)
}

ggchord_project_interval <- function(start, end, seq_id, ref, location_type = c("start", "end")) {
  loc <- ggchord_location_type(location_type, interval = TRUE)
  w <- ggchord_cell_width(seq_id, ref)
  custom <- ggchord_custom_domain_start(seq_id, ref)
  q1 <- ggchord_anchor_fraction(loc[1L])
  q2 <- ggchord_anchor_fraction(loc[2L])
  if (is.null(custom)) {
    return(list(
      start = if (q1 == 1) start else start - w * (1 - q1),
      end = if (q2 == 1) end else end - w * (1 - q2)
    ))
  }
  a <- ifelse(is.finite(custom), custom, w)
  list(start = ggchord_local_pos(start, a, w, q1), end = ggchord_local_pos(end, a, w, q2))
}

ggchord_interval_length <- function(start, end, seq_id, ref) {
  w <- ggchord_cell_width(seq_id, ref)
  end - start + w
}

ggchord_inverse_pos <- function(local_pos, seq_id, ref, location_type = "center", boundary = FALSE) {
  if (!length(local_pos)) return(local_pos)
  w <- ggchord_cell_width(seq_id, ref)
  custom <- ggchord_custom_domain_start(seq_id, ref)
  if (isTRUE(boundary)) {
    if (is.null(custom)) return(local_pos)
    a <- ifelse(is.finite(custom), custom, w)
    return(if (all(w == 1)) local_pos else local_pos + ifelse(w == 0, a, 0))
  }
  q <- ggchord_anchor_fraction(location_type)
  if (is.null(custom)) {
    if (q == 1) return(local_pos)
    return(local_pos + w * (1 - q))
  }
  a <- ifelse(is.finite(custom), custom, w)
  local_pos + a - w * q
}

# ==============================================================================
# Unified 1D Projection & Measurement Core (Position / Span / Inverse)
# ==============================================================================
# Maps source or local positions through anchor conversion and optional
# piecewise scaling into display-axis coordinates d in [0, display_len].
ggchord_1d_position <- function(pos, seq_id, ref, location_type = "center", boundary = FALSE) {
  if (!length(pos)) return(pos)
  u <- ggchord_project_pos(pos, seq_id, ref, location_type = location_type, boundary = boundary)
  pw <- if (is.list(ref)) ref$piecewise else NULL
  if (!is.null(pw)) ggchord_piecewise_map(u, seq_id, pw) else u
}

# Actual displayed span of an ascending interval [start, end] after domain
# boundary conversion and optional piecewise scaling (in display units, or in
# 1D layout units when in_layout = TRUE on a collinear reference).
ggchord_1d_span <- function(start, end, seq_id, ref, location_type = c("start", "end"),
                            boundary = FALSE, in_layout = FALSE) {
  if (!length(start)) return(numeric())
  if (isTRUE(boundary)) {
    a <- ggchord_domain_start(seq_id, ref)
    w <- ggchord_cell_width(seq_id, ref)
    shift <- ifelse(w == 0, a, 0)
    u1 <- start - shift
    u2 <- end - shift
  } else {
    proj <- ggchord_project_interval(start, end, seq_id, ref, location_type = location_type)
    u1 <- proj$start
    u2 <- proj$end
  }
  pw <- if (is.list(ref)) ref$piecewise else NULL
  if (!is.null(pw)) {
    d1 <- ggchord_piecewise_map(u1, seq_id, pw)
    d2 <- ggchord_piecewise_map(u2, seq_id, pw)
    span <- abs(d2 - d1)
  } else {
    span <- abs(u2 - u1)
  }
  if (isTRUE(in_layout) && is.list(ref) && !is.null(ref$x_scale)) {
    span <- span * ggchord_collinear_scale(seq_id, ref)
  }
  span
}

# Closed-form inverse from display-axis coordinate d in [0, display_len] back
# to source/local coordinate on a single display instance_id.
ggchord_1d_inverse <- function(d, seq_id, ref, location_type = "center", boundary = FALSE) {
  if (!length(d)) return(d)
  pw <- if (is.list(ref)) ref$piecewise else NULL
  u <- if (!is.null(pw)) ggchord_piecewise_inverse(d, seq_id, pw) else d
  ggchord_inverse_pos(u, seq_id, ref, location_type = location_type, boundary = boundary)
}

ggchord_address <- function(data, reference, location_type = NULL, second = FALSE,
                            cuts = FALSE, area = FALSE) {
  if (inherits(data, "ggchord_address")) ggchord_stop("Address has already been projected")
  suffix <- if (second) "2" else ""
  field <- function(key) data[[paste0(key, suffix)]]
  ids <- field("seq_id")
  at <- match(ids, reference$seq_id)
  if (is.null(ids) || anyNA(at)) ggchord_stop("Address requires a known seq_id", suffix)
  limit <- reference$length[at]
  a <- ggchord_domain_start(ids, reference)
  w <- ggchord_cell_width(ids, reference)
  is_pt <- w == 0
  interval <- !is.null(field("start")) || !is.null(field("end"))
  point <- !is.null(field("pos"))
  boundary <- !is.null(field("boundary"))
  if (sum(interval, point, boundary) != 1L)
    ggchord_stop("Map one address per endpoint: pos, start and end, or boundary")
  if (boundary && !is.null(location_type))
    ggchord_stop("A true boundary cannot have a location_type")
  lo <- if (interval) field("start") else if (point) field("pos") else field("boundary")
  hi <- if (interval) field("end") else lo
  check <- function(x) {
    if (boundary && is.logical(x) && all(is.na(x))) x <- as.numeric(x)
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(limit) ||
        any(is.nan(x)) || (!boundary && anyNA(x))) {
      ggchord_stop("Source address must contain finite numeric coordinates")
    }
    bad <- !is.na(x) & ifelse(
      is_pt,
      !is.finite(x) | x < a | x > a + limit,
      !is.finite(x) | x != trunc(x) | x < as.integer(!boundary) | x > limit
    )
    if (any(bad)) {
      if (any(is_pt[bad])) {
        ggchord_stop("Point-domain source address must contain finite numbers within its reference domain")
      }
      ggchord_stop("Source address must contain whole numbers in ",
        if (boundary) "0..length" else "1..length")
    }
    x
  }
  lo <- check(lo)
  hi <- check(hi)
  if (interval && any(hi < lo)) ggchord_stop("Source interval must be ascending")
  type <- ggchord_location_type(location_type, interval, cuts)
  left <- if (boundary) ifelse(is_pt, lo - a, lo) else ggchord_project_pos(lo, ids, reference, type[1L])
  right <- if (boundary) ifelse(is_pt, hi - a, hi) else ggchord_project_pos(hi, ids, reference, type[length(type)])
  # On point domains (w = 0), start == end yields zero width (rendered as a point/tick).
  if (interval && any(right < left | (area & !is_pt & right == left)))
    ggchord_stop("Invalid projected span. Use a point for zero-width areas")
  result <- data.frame(seq_id = as.character(ids), source_start = lo, source_end = hi,
    left = left, right = right, status = ifelse(is.na(left), "unknown", "known"))
  class(result) <- c("ggchord_address", class(result))
  result
}

# Each row keeps its original event identity. A long event can have one row
# per side, and wide events retain order even when the second edge is lower.
ggchord_event_addresses <- function(data, mapping, reference, params) {
  keys <- names(mapping)
  long <- "pair_member" %in% keys
  interval <- any(c("start", "end") %in% keys)
  point <- "pos" %in% keys
  edges <- intersect(c("boundary", "boundary2"), keys)
  if (sum(interval, point, length(edges) > 0L) != 1L ||
      (long && (interval || "boundary2" %in% keys)) || (point && !long))
    ggchord_stop("geom_cuts(): choose an interval, true boundaries or keyed members")
  if (is.null(reference)) ggchord_stop("geom_cuts(): a source reference is required")
  if (long) {
    ggchord_required_mapping(mapping, c("feature_id", "pair_member"), "geom_cuts()")
    if (anyNA(data$feature_id) || any(!nzchar(trimws(as.character(data$feature_id)))) ||
        any(!data$pair_member %in% c("first", "second")) ||
        anyDuplicated(data[c("seq_id", "feature_id", "pair_member")]))
      ggchord_stop("geom_cuts(): each event requires unique first or second members")
  }
  if (length(edges) && !is.null(params$location_type))
    ggchord_stop("geom_cuts(): true boundaries exclude location_type")
  if (!interval && isTRUE(params$anchor_explicit))
    ggchord_stop("geom_cuts(): anchor applies only to an interval")
  first <- second <- rep(NA_real_, nrow(data))
  if (interval) {
    ggchord_required_mapping(mapping, c("start", "end"), "geom_cuts()")
    pos <- ggchord_address(data[c("seq_id", "start", "end")], reference,
      params$location_type, cuts = TRUE)
    data$.event_start <- pos$left
    data$.event_end <- pos$right
    choices <- list(start = pos$left, center = (pos$left + pos$right) / 2, end = pos$right)
    anchor <- params$cut_anchor
    if (!is.character(anchor) || !length(anchor) %in% 1:2 || any(!anchor %in% names(choices)))
      ggchord_stop("geom_cuts(): invalid anchor")
    first <- choices[[anchor[1L]]]
    second <- choices[[tail(anchor, 1L)]]
  } else {
    if (point) first <- ggchord_address(data[c("seq_id", "pos")], reference,
      params$location_type)$left
    for (key in edges) {
      input <- data[c("seq_id", key)]
      names(input)[2L] <- "boundary"
      value <- ggchord_address(input, reference)$left
      if (key == "boundary") first <- value else second <- value
    }
    if (long) {
      other <- data$pair_member == "second"
      second[other] <- first[other]
      first[other] <- NA_real_
    }
  }
  unknown <- is.na(first) & is.na(second)
  prepared <- identical(attr(data, "ggchord_annotation_location", exact = TRUE), "cut") ||
    isTRUE(attr(data, "ggchord_data_report", exact = TRUE)$operation %in%
      c("find_restriction_sites", "as_ggchord_restriction_sites", "filter_restriction_sites"))
  fallback <- rep(NA_real_, nrow(data))
  # Known cuts clipped outside a focus window or out of source bounds must
  # never fall back to the recognition center as though cuts were unknown.
  source_known <- if ("source_cut_status" %in% names(data)) {
    data$source_cut_status %in% c("complete", "partial")
  } else {
    rep(FALSE, nrow(data))
  }
  if ("cut_out_of_bounds" %in% names(data)) {
    source_known <- source_known | (!is.na(data$cut_out_of_bounds) & data$cut_out_of_bounds)
  }
  if (prepared && "pos" %in% names(data) && is.numeric(data$pos)) {
    limit <- reference$length[match(data$seq_id, reference$seq_id)]
    valid_recog <- unknown & !source_known & is.finite(data$pos) & data$pos == trunc(data$pos) &
      data$pos >= 1 & data$pos <= limit
    fallback[valid_recog] <- ggchord_cell_edge(data$pos[valid_recog], "center")
  }
  data$.cut_fallback_pos <- fallback
  if (any(unknown)) {
    if (identical(params$unknown_cut, "error") && any(!source_known[unknown]))
      ggchord_stop("geom_cuts(): unknown event address")
    with_recog <- unknown & !is.na(fallback)
    without_recog <- unknown & !source_known & is.na(fallback)
    if (any(with_recog))
      warning("geom_cuts(): falling back to prepared recognition site for ",
        sum(with_recog), " unknown cut record(s) (tick only)", call. = FALSE)
    if (any(without_recog))
      warning("geom_cuts(): no known member or declared recognition point for ",
        sum(without_recog), " record(s)", call. = FALSE)
  }
  data$.member_first_status <- if (!interval && !long && !"boundary" %in% keys)
    rep("undeclared", nrow(data)) else ifelse(is.na(first), "unknown", "known")
  data$.member_second_status <- if (!interval && !long && !"boundary2" %in% keys)
    rep("undeclared", nrow(data)) else ifelse(is.na(second), "unknown", "known")
  if (long) {
    data$.member_first_status[data$pair_member == "second"] <- "undeclared"
    data$.member_second_status[data$pair_member == "first"] <- "undeclared"
  }
  data$.event_key <- if ("feature_id" %in% keys) as.character(data$feature_id) else
    data[["record_key"]] %||% as.character(seq_len(nrow(data)))
  event <- ggchord_annotation_key(data$seq_id, data$.event_key)
  if (!long && anyDuplicated(event)) ggchord_stop("Duplicate cleavage event identity")
  data$.preferred_member <- ifelse(event %in% event[!is.na(first)], "first", "second")
  data$.member_first <- first
  data$.member_second <- second
  data$.site_edge <- ifelse(is.na(first), second, first)
  data
}
