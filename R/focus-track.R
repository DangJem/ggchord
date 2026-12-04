
#' Crop a quantitative track to explicit windows
#'
#' Local references use the window IDs. Points are retained only when they
#' are present in the window. Signals keep their original values and
#' measurement units. Earliest source coordinates are available through
#' the source columns and [data_report()].
#' A declared coordinate unit must agree with the observation's reference.
#'
#' @param data Track data frame.
#' @param sequences Complete reference dictionary.
#' @param loci Window table with accver, start, end and distinct locus_id.
#' @param type `"point"` uses pos. `"interval"` uses start and end.
#' @param boundary `"trim"` intersects intervals with the window, and
#'   `"drop"` keeps whole observations only.
#' @return A focused track table with source positions and a data report.
#' @export
#' @examples
#' seqs <- data.frame(
#'   accver = c("A", "B"), length = c(1000, 800),
#'   sequence_unit = "bp", topology = "linear"
#' )
#'
#' signal <- data.frame(accver = rep(c("A", "B"), each = 3),
#'   pos = rep(c(100, 400, 700), 2), value = c(2, 5, 3, 1, 4, 2))
#'
#' loci <- data.frame(accver="A", start=50, end=500, locus_id="A_local")
#' local_signal <- focus_ggchord_track(signal, seqs, loci, type="point")
#' data_report(local_signal)$lineage
focus_ggchord_track <- function(data, sequences, loci, type = "point", boundary = "trim") {
  ggchord_local_console_errors()
  seq_data <- sequences
  type <- ggchord_match_arg(type, c("point", "interval"))
  boundary <- ggchord_match_arg(boundary, c("trim", "drop"))
  caller <- "focus_ggchord_track()"
  seq_data <- as_ggchord_seq(seq_data)
  if (!is.data.frame(data)) ggchord_stop(caller, ": data must be a data.frame")
  coords <- if (type == "point") "pos" else c("start", "end")
  ggchord_require_columns(data, c("accver", coords), caller)
  ids <- ggchord_conversion_ids(data$accver, caller)
  ggchord_conversion_coordinates(data, coords, caller)
  at <- match(ids, seq_data$accver)
  if (anyNA(at) || any(vapply(coords, function(name) any(data[[name]] > seq_data$length[at]), logical(1))))
    ggchord_stop(caller, ": coordinates must lie within known sequence lengths")
  ggchord_check_declared_unit(data[["sequence_unit"]], seq_data$sequence_unit[at], caller)
  if (type == "interval" && any(data$start > data$end)) ggchord_stop(caller,
    ": split origin-crossing intervals explicitly before linear window selection")
  windows <- ggchord_explicit_focus_loci(seq_data, loci, 0, caller)
  source <- ggchord_focus_source(seq_data)
  start <- if (type == "point") data$pos else data$start
  end <- if (type == "point") start else data$end
  hits <- ggchord_track_window_hits(at, start, end, match(windows$.source_accver, seq_data$accver),
    windows$.focus_start, windows$.focus_end, boundary)
  lineage <- hits$input
  # Row binding can reconstruct dimnames, POSIXlt fields and subclass
  # attributes. Keep those input methods when gathering structured metadata.
  standard_attributes <- c("names", "row.names", "class", "groups", "ggchord_track_focus", "ggchord_data_report")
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
    a <- start[lineage]
    b <- end[lineage]
    out$accver <- windows$.output_accver[hits$window]
    out$.source_accver <- ggchord_track_source_values(out[[".source_accver"]], source$accver[at[lineage]])
    out$.source_row <- ggchord_track_source_values(out[[".source_row"]], lineage)
    out$.source_origin <- origin + lo - 1
    if (type == "point") {
      out$.source_pos <- ggchord_track_source_values(out[[".source_pos"]], a + origin - 1)
      out$pos <- a - lo + 1
    } else {
      out$.source_start <- ggchord_track_source_values(out[[".source_start"]], a + origin - 1)
      out$.source_end <- ggchord_track_source_values(out[[".source_end"]], b + origin - 1)
      out$start <- pmax(a, lo) - lo + 1
      out$end <- pmin(b, hi) - lo + 1
      out$.truncated_left <- ggchord_track_truncated(out[[".truncated_left"]]) | a < lo
      out$.truncated_right <- ggchord_track_truncated(out[[".truncated_right"]]) | b > hi
    }
  }
  rownames(out) <- NULL
  attr(out, "ggchord_track_focus") <- list(type = type, input_rows = nrow(data),
    output_input_rows = lineage, omitted_rows = setdiff(seq_len(nrow(data)), lineage),
    windows = windows, source_focus = attr(data, "ggchord_track_focus"))
  out$source_accver <- out[[".source_accver"]] %||% character()
  if (type == "point") out$source_position <- out[[".source_pos"]] %||% numeric()
  else {
    out$source_start <- out[[".source_start"]] %||% numeric()
    out$source_end <- out[[".source_end"]] %||% numeric()
  }
  ggchord_attach_data_report(out, "focus_ggchord_track", inputs = data_report(data),
    lineage = data.frame(output_row = seq_along(lineage), input_row = lineage),
    metadata = attr(out, "ggchord_track_focus"))
}

# Locate candidate spans in the sorted observations of each reference. The
# prefix maximum keeps intervals that start earlier but reach into a window.
ggchord_track_window_hits <- function(ref, start, end, window_ref, lower, upper, boundary) {
  rows <- split(seq_along(ref), ref)
  windows <- split(seq_along(window_ref), window_ref)
  members <- vector("list", length(window_ref))
  for (key in intersect(names(rows), names(windows))) {
    i <- rows[[key]]
    i <- i[order(start[i], method = "radix")]
    j <- windows[[key]]
    starts <- start[i]
    last <- findInterval(upper[j], starts)
    lower_index <- if (boundary == "drop") starts else cummax(end[i])
    first <- findInterval(lower[j], lower_index, left.open = TRUE) + 1L
    for (k in which(first <= last)) {
      candidates <- i[seq.int(first[k], last[k])]
      w <- j[k]
      keep <- if (boundary == "drop") end[candidates] <= upper[w] else end[candidates] >= lower[w]
      members[[w]] <- candidates[keep]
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
