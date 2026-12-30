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

ggchord_cell_edge <- function(cell, type, continuous = FALSE) {
  if (isTRUE(continuous)) return(cell)
  cell - unname(c(start = 1, center = .5, end = 0)[type])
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
  ref_unit <- ggchord_sequence_unit(reference, "Address")
  is_cont <- ggchord_is_continuous_unit(ref_unit)
  interval <- !is.null(field("start")) || !is.null(field("end"))
  point <- !is.null(field("pos"))
  boundary <- !is.null(field("boundary"))
  if (sum(interval, point, boundary) != 1L)
    ggchord_stop("Map one address per endpoint: pos, start and end, or boundary")
  if (is_cont && isTRUE(cuts))
    ggchord_stop("Cut boundaries require discrete bp coordinates")
  if (is_cont && !is.null(location_type))
    ggchord_stop("location_type applies only to discrete residue coordinates (bp or aa)")
  if (boundary && !is.null(location_type))
    ggchord_stop("A true boundary cannot have a location_type")
  lo <- if (interval) field("start") else if (point) field("pos") else field("boundary")
  hi <- if (interval) field("end") else lo
  check <- function(x) {
    if (boundary && is.logical(x) && all(is.na(x))) x <- as.numeric(x)
    if (is_cont) {
      if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(limit) ||
          any(is.nan(x)) || (!boundary && anyNA(x)) ||
          any(!is.na(x) & (!is.finite(x) | x < 0 | x > limit)))
        ggchord_stop("Continuous source address must contain finite numbers in 0..length")
      return(x)
    }
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(limit) ||
        any(is.nan(x)) || (!boundary && anyNA(x)) ||
        any(!is.na(x) & (!is.finite(x) | x != trunc(x) | x < as.integer(!boundary) | x > limit)))
      ggchord_stop("Source address must contain whole numbers in ",
        if (boundary) "0..length" else "1..length")
    x
  }
  lo <- check(lo)
  hi <- check(hi)
  if (interval && any(hi < lo)) ggchord_stop("Source interval must be ascending")
  type <- if (is_cont) NULL else ggchord_location_type(location_type, interval, cuts)
  left <- if (boundary || is_cont) lo else ggchord_cell_edge(lo, type[1L])
  right <- if (boundary || is_cont) hi else ggchord_cell_edge(hi, type[length(type)])
  if (interval && any(right < left | (area & right == left)))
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
