
#' Crop a quantitative track to explicit windows
#'
#' Local references use the window IDs. Points are retained only when they
#' are present in the window. Signals keep their original values and
#' measurement units. Earliest source coordinates are available through
#' the source columns and [data_report()]. Each derived record is identified
#' by its parent and effective source window, independently of the order
#' or presence of other windows.
#' A declared coordinate unit must agree with the observation's reference.
#' Discrete windows retain one-based local positions. Continuous windows
#' translate real coordinates directly to a zero-based local reference.
#' With segmented interval input, segments are cropped and translated to each
#' window along with the parent interval. A parent with supplied segments is
#' omitted from a window if no non-gap segment remains. NULL or zero-row
#' segment tables retain the ordinary unsegmented interval behaviour.
#'
#' @param data Track data frame.
#' @param sequences Complete reference dictionary.
#' @param loci Window table with seq_id, start, end and distinct locus_id.
#' @param kind `"point"` uses pos. `"interval"` uses start and end.
#' @param boundary `"trim"` intersects intervals with the window, and
#'   `"drop"` keeps whole observations only.
#' @return A focused track table with source positions and a data report.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' signal <- data.frame(seq_id = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' loci <- data.frame(seq_id = "A", start = 50, end = 500, locus_id = "A_local")
#' local_signal <- focus_ggchord_track(signal, seqs, loci, kind = "point")
#' data_report(local_signal)$lineage
focus_ggchord_track <- function(data, sequences, loci, kind = "point", boundary = "trim") {

  seq_data <- sequences
  kind <- ggchord_match_arg(kind, c("point", "interval"))
  boundary <- ggchord_match_arg(boundary, c("trim", "drop"))
  caller <- "focus_ggchord_track()"
  seq_data <- as_ggchord_seq(seq_data)
  if (!is.data.frame(data)) ggchord_stop(caller, ": data must be a data.frame")
  data <- ggchord_focus_source_records(data, "focus_ggchord_track")
  source_ev <- attr(data, "ggchord_evidence", exact = TRUE)
  coords <- if (kind == "point") "pos" else c("start", "end")
  ggchord_require_columns(data, c("seq_id", coords), caller)
  ids <- ggchord_conversion_ids(data$seq_id, caller)
  at <- match(ids, seq_data$seq_id)
  shift <- ggchord_focus_origin_shift(seq_data, at)
  dom_start <- ggchord_domain_start(seq_data$seq_id, seq_data)
  dom_end <- ggchord_domain_end(seq_data$seq_id, seq_data)
  ggchord_focus_check_coordinates(data, coords, shift, caller)
  if (anyNA(at) || any(vapply(coords, function(name) any(data[[name]] < dom_start[at] | data[[name]] > dom_end[at]), logical(1))))
    ggchord_stop(caller, ": coordinates must lie within known sequence lengths")
  ggchord_check_declared_domain(data[["domain_type"]], (seq_data$domain_type %||% rep("cell", nrow(seq_data)))[at], caller)
  if (kind == "interval" && any(data$start > data$end)) ggchord_stop(caller,
    ": split origin-crossing intervals explicitly before linear window selection")
  windows <- ggchord_explicit_focus_loci(seq_data, loci, 0, caller)
  source <- ggchord_focus_source(seq_data)
  start <- if (kind == "point") data$pos else data$start
  end <- if (kind == "point") start else data$end
  hits <- ggchord_track_window_hits(at, start, end, match(windows$.source_seq_id, seq_data$seq_id),
    windows$.focus_start, windows$.focus_end, boundary)
  lineage <- hits$input
  projected <- NULL
  if (kind == "interval" && "segments" %in% names(data)) {
    parts <- data[["segments"]]
    if (!is.list(parts) || !is.null(dim(parts)))
      ggchord_stop(caller, ": segments must be a list of interval tables")
    # Coverage treats NULL and zero-row tables as unsegmented observations.
    # Do not confuse them with a compound interval whose parts were all cut.
    empty <- vapply(parts, function(x) is.null(x) ||
      (is.data.frame(x) && !nrow(x)), logical(1))
    check <- data
    if (any(shift == 0L)) check$domain_type <- (seq_data$domain_type %||% rep("cell", nrow(seq_data)))[at]
    if (any(empty)) check$segments[empty] <- list(NULL)
    ggchord_validate_feature_segments(check, caller)
    projected <- parts[lineage]
    keep <- rep(TRUE, length(lineage))
    for (j in which(!empty[lineage])) {
      i <- lineage[j]
      w <- hits$window[j]
      piece <- ggchord_focus_nested_intervals(parts[[i]],
        windows$.focus_start[w], windows$.focus_end[w], source$origin[at[i]], caller,
        seq_id = windows$.output_accver[w], continuous = shift[i] == 0L)
      keep[j] <- nrow(piece) > 0L && (is.null(piece[["segment_type"]]) ||
        any(!piece[["segment_type"]] %in% "gap"))
      projected[[j]] <- piece
    }
    lineage <- lineage[keep]
    hits$window <- hits$window[keep]
    projected <- projected[keep]
  }
  # Row binding can reconstruct dimnames, POSIXlt fields and subclass
  # attributes. Keep those input methods when gathering structured metadata.
  standard_attributes <- c("names", "row.names", "class", "groups", "ggchord_track_focus",
    "ggchord_data_report", "ggchord_evidence", "ggchord_import",
    "ggchord_conversion", "ggchord_projection", "ggchord_focus",
    "ggchord_link_report", "ggchord_translation", "ggchord_annotation_location",
    "ggchord_gap_chars", "ggchord_location_type")
  bind_rows <- length(lineage) > 1L && (
    !all(names(attributes(data)) %in% standard_attributes) ||
    any(vapply(data, function(x) !is.null(dim(x)) || inherits(x, "POSIXlt"), logical(1)))
  )
  out <- if (bind_rows) {
    ggchord_rbind_fill(lapply(lineage, function(i) data[i, , drop = FALSE]))
  } else data[lineage, , drop = FALSE]
  if (length(lineage)) {
    lo <- windows$.focus_start[hits$window]
    hi <- unname(windows$.focus_end[hits$window])
    origin <- source$origin[at[lineage]]
    local_shift <- shift[lineage]
    ref_start <- dom_start[at[lineage]]
    a <- start[lineage]
    b <- end[lineage]
    out$seq_id <- windows$.output_accver[hits$window]
    out$.source_seq_id <- ggchord_track_source_values(out[[".source_seq_id"]], source$seq_id[at[lineage]])
    out$.source_row <- ggchord_track_source_values(out[[".source_row"]], lineage)
    out$.source_origin <- origin + lo - ref_start
    if (kind == "point") {
      out$.source_pos <- ggchord_track_source_values(out[[".source_pos"]], a + origin - ref_start)
      out$pos <- a - lo + local_shift
    } else {
      if (!is.null(projected)) out$segments <- projected
      out$.source_start <- ggchord_track_source_values(out[[".source_start"]], a + origin - ref_start)
      out$.source_end <- ggchord_track_source_values(out[[".source_end"]], b + origin - ref_start)
      out$start <- pmax(a, lo) - lo + local_shift
      out$end <- pmin(b, hi) - lo + local_shift
      out$.truncated_left <- ggchord_track_truncated(out[[".truncated_left"]]) | a < lo
      out$.truncated_right <- ggchord_track_truncated(out[[".truncated_right"]]) | b > hi
    }
  }
  rownames(out) <- NULL
  attr(out, "ggchord_track_focus") <- list(kind = kind, input_rows = nrow(data),
    omitted_rows = setdiff(seq_len(nrow(data)), lineage),
    windows = windows, source_focus = attr(data, "ggchord_track_focus"))
  out$source_seq_id <- out[[".source_seq_id"]] %||% character()
  if (kind == "point") out$source_position <- out[[".source_pos"]] %||% numeric()
  else {
    out$source_start <- out[[".source_start"]] %||% numeric()
    out$source_end <- out[[".source_end"]] %||% numeric()
  }
  out <- ggchord_mark_table(out, if (kind == "interval") "interval_signal" else "point_signal")
  out <- ggchord_focus_record_table(out, "focus_ggchord_track",
    ggchord_focus_window_records(seq_data, windows), source_evidence = source_ev)
  ggchord_attach_data_report(out, "focus_ggchord_track", inputs = data_report(data),
    lineage = data.frame(output_row = seq_along(lineage), input_row = lineage,
      record_key = out$record_key, stringsAsFactors = FALSE),
    metadata = attr(out, "ggchord_track_focus"))
}

# Locate matches within each reference. Complete containment can exclude
# intervals by their start before checking the right endpoint.
ggchord_track_window_hits <- function(ref, start, end, window_ref, lower, upper, boundary) {
  rows <- split(seq_along(ref), ref)
  windows <- split(seq_along(window_ref), window_ref)
  members <- vector("list", length(window_ref))
  for (key in intersect(names(rows), names(windows))) {
    i <- rows[[key]]
    i <- i[order(start[i], method = "radix")]
    j <- windows[[key]]
    starts <- start[i]
    if (boundary == "trim") {
      hits <- ggchord_interval_overlap_pairs(starts, end[i], lower[j], upper[j])
      members[j] <- split(i[hits$input], factor(j[hits$window], levels = j))
      next
    }
    last <- findInterval(upper[j], starts)
    first <- findInterval(lower[j], starts, left.open = TRUE) + 1L
    for (k in which(first <= last)) {
      candidates <- i[seq.int(first[k], last[k])]
      w <- j[k]
      members[[w]] <- candidates[end[candidates] <= upper[w]]
    }
  }
  input <- as.integer(unlist(members, use.names = FALSE))
  window <- rep.int(seq_along(members), lengths(members))
  # Public outputs preserve the input row, then the caller's window order.
  sorted <- order(input, window, method = "radix")
  list(input = input[sorted], window = window[sorted])
}

# Preserve the earliest finite source coordinate from a previously focused table.
ggchord_track_source_values <- function(previous, fallback) {
  if (!is.numeric(previous)) return(fallback)
  keep <- is.finite(previous)
  if (all(keep)) return(previous)
  if (!any(keep)) return(fallback)
  fallback[keep] <- previous[keep]
  fallback
}

ggchord_track_truncated <- function(previous) {
  if (is.logical(previous)) previous %in% TRUE else FALSE
}
