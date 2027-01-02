# Synchronized locus focusing for sequence, ribbon and annotation tables.

ggchord_focus_validate_loci <- function(seq_data, loci, expand, caller) {
  if (!is.data.frame(seq_data) ||
      !all(c("seq_id", "length") %in% names(seq_data))) {
    ggchord_stop(caller, ": seq_data must contain seq_id and length")
  }
  if (!is.data.frame(loci) ||
      !all(c("seq_id", "start", "end") %in% names(loci))) {
    ggchord_stop(caller, ": loci must contain seq_id, start and end")
  }
  if (nrow(loci) == 0L) ggchord_stop(caller, ": loci must not be empty")
  seq_ids <- as.character(seq_data$seq_id)
  if (anyNA(seq_ids) || any(!nzchar(seq_ids)) || anyDuplicated(seq_ids) ||
      !is.numeric(seq_data$length) || any(!is.finite(seq_data$length)) ||
      any(seq_data$length <= 0)) {
    ggchord_stop(caller, ": seq_data must contain unique IDs and positive lengths")
  }
  if (!is.numeric(loci$start) || !is.numeric(loci$end) ||
      any(!is.finite(loci$start)) || any(!is.finite(loci$end))) {
    ggchord_stop(caller, ": loci start and end must be finite numbers")
  }
  if (!is.numeric(expand) || anyNA(expand) || any(!is.finite(expand)) ||
      any(expand < 0) || !length(expand) ||
      !(length(expand) %in% c(1L, nrow(loci)))) {
    ggchord_stop(caller, ": expand must be one non-negative number or one per locus")
  }
  if (length(expand) == 1L) expand <- rep(expand, nrow(loci))

  out <- as.data.frame(loci, stringsAsFactors = FALSE)
  out$seq_id <- as.character(out$seq_id)
  unknown <- setdiff(unique(out$seq_id), seq_ids)
  if (length(unknown)) {
    ggchord_stop(caller, ": loci contain unknown sequence ID(s): ",
                 paste(unknown, collapse = ", "))
  }
  dom_starts <- setNames(ggchord_domain_start(seq_ids, seq_data), seq_ids)
  dom_ends <- setNames(ggchord_domain_end(seq_ids, seq_data), seq_ids)
  out$.source_seq_id <- out$seq_id
  shift <- ggchord_focus_origin_shift(seq_data, match(out$seq_id, seq_ids))
  out$.focus_start <- pmax(dom_starts[out$seq_id], pmin(out$start, out$end) - expand)
  out$.focus_end <- pmin(dom_ends[out$seq_id], pmax(out$start, out$end) + expand)
  if (any(out$.focus_end < out$.focus_start |
      (shift == 0L & out$.focus_end == out$.focus_start))) {
    ggchord_stop(caller, ": every expanded locus must overlap its sequence")
  }
  out$.locus_row <- seq_len(nrow(out))

  if ("locus_id" %in% names(out)) {
    output_id <- as.character(out$locus_id)
    if (anyNA(output_id) || any(!nzchar(output_id))) {
      ggchord_stop(caller, ": locus_id must be non-missing and non-empty")
    }
  } else {
    repeated <- duplicated(out$seq_id) | duplicated(out$seq_id, fromLast = TRUE)
    output_id <- out$seq_id
    output_id[repeated] <- paste0(
      out$seq_id[repeated], ":", out$.focus_start[repeated], "-",
      out$.focus_end[repeated]
    )
  }
  if (anyDuplicated(output_id)) {
    ggchord_stop(caller, ": focused sequence IDs must be unique; supply unique locus_id values")
  }
  out$.output_accver <- output_id
  out
}

ggchord_focus_link_window_pairs <- function(ids, start, end, ids2, start2, end2,
                                           window_ids, lower, upper, boundary) {
  q <- ggchord_track_window_hits(ids, pmin(start, end), pmax(start, end),
    window_ids, lower, upper, boundary)
  s <- ggchord_track_window_hits(ids2, pmin(start2, end2), pmax(start2, end2),
    window_ids, lower, upper, boundary)
  pairs <- merge(data.frame(input = q$input, first = q$window),
    data.frame(input = s$input, second = s$window), by = "input", sort = FALSE)
  pairs[order(pairs$input, pairs$first, pairs$second), , drop = FALSE]
}

# Match the row names formerly produced by binding individual selected rows.
# Record keys, not these display row names, establish scientific identity.
ggchord_focus_row_names <- function(data, input) {
  rows <- attr(data, "row.names")[input]
  if (is.integer(rows) && length(rows)) {
    prefix <- seq_len(match(FALSE, rows == 1L, nomatch = length(rows) + 1L) - 1L)
    rows[prefix] <- prefix
  }
  if (anyDuplicated(rows)) make.unique(as.character(rows), sep = "") else rows
}

# Base row binding can reconstruct matrix dimnames and POSIXlt columns.
# Preserve that behaviour for structured metadata while ordinary columns
# use a single indexed gather.
ggchord_focus_gather <- function(data, input, canonical = FALSE) {
  structured <- length(input) > 1L && any(vapply(data, function(x)
    !is.null(dim(x)) || inherits(x, "POSIXlt"), logical(1)))
  if (structured) {
    rows <- lapply(input, function(i) data[i, , drop = FALSE])
    if (!canonical) rows <- lapply(rows, as.data.frame, stringsAsFactors = FALSE)
    return(ggchord_rbind_fill(rows))
  }
  out <- data[input, , drop = FALSE]
  if (canonical) out else as.data.frame(out, stringsAsFactors = FALSE)
}

# The window index already establishes overlap, including for point-sized
# intervals. Express each endpoint window in alignment traversal fractions.
ggchord_focus_interval <- function(a, b, lo, hi) {
  span <- b - a
  t1 <- (lo - a) / span
  t2 <- (hi - a) / span
  list(start = ifelse(span == 0, 0, pmax(0, pmin(t1, t2))),
    end = ifelse(span == 0, 1, pmin(1, pmax(t1, t2))))
}

# Focus transforms genomic coordinates, including nested annotation tables.
# Provenance is kept separately so repeated focusing still maps back to the
# original sequence rather than treating the previous window as a new genome.
ggchord_focus_origin_shift <- function(seq_data, rows = seq_len(nrow(seq_data))) {
  ggchord_local_origin(as.character(seq_data$seq_id)[rows], seq_data)
}

ggchord_focus_check_coordinates <- function(data, fields, shift, caller) {
  if (all(shift == 1L)) return(ggchord_conversion_coordinates(data, fields, caller))
  if (all(shift == 0L)) return(ggchord_conversion_coordinates(data, fields, caller,
    continuous = TRUE))
  ggchord_conversion_coordinates(data[shift == 1L, fields, drop = FALSE], fields, caller)
  ggchord_conversion_coordinates(data[shift == 0L, fields, drop = FALSE], fields, caller,
    continuous = TRUE)
}

ggchord_focus_source <- function(seq_data) {
  number <- function(name, fallback) {
    value <- seq_data[[name]]
    if (is.null(value)) return(fallback)
    value <- as.numeric(value)
    ifelse(is.finite(value), value, fallback)
  }
  default_origin <- ggchord_domain_start(seq_data$seq_id, seq_data)
  origin <- number("source_origin", number(".source_origin",
    number(".source_start", number(".focus_start", default_origin))))
  source_seq_id <- as.character(seq_data$source_seq_id %||% seq_data[[".source_seq_id"]] %||% seq_data$seq_id)
  source_length <- number("source_length", number(".source_length", if (".focus_start" %in% names(seq_data)) {
    rep(NA_real_, nrow(seq_data))
  } else as.numeric(seq_data$length)))
  list(origin = origin, seq_id = source_seq_id, length = source_length)
}

# Use the effective, expanded window in root coordinates. Its identity is
# independent of other windows and of the order in which they are requested.
ggchord_focus_window_records <- function(sequences, windows) {
  root <- ggchord_focus_source(sequences)
  at <- match(windows$.source_seq_id, sequences$seq_id)
  dom_start <- ggchord_domain_start(sequences$seq_id[at], sequences)
  data.frame(window_id = windows$.output_accver,
    window_seq_id = root$seq_id[at],
    window_start = root$origin[at] + windows$.focus_start - dom_start,
    window_end = root$origin[at] + windows$.focus_end - dom_start)
}

ggchord_focus_record_table <- function(x, operation, windows, source_evidence,
                                      window_id = x$seq_id, window_id2 = NULL) {
  window <- windows[match(window_id, windows$window_id), , drop = FALSE]
  if (!is.null(window_id2)) {
    second <- windows[match(window_id2, windows$window_id), , drop = FALSE]
    names(second) <- paste0(names(second), "2")
    rownames(second) <- rownames(window) <- NULL
    window <- cbind(window, second)
  }
  rownames(window) <- NULL
  ggchord_record_table(x, operation, source_evidence = source_evidence,
    always_derive = TRUE, window = window)
}

ggchord_focus_points <- function(value, lo, hi, continuous = FALSE) {
  value <- suppressWarnings(as.numeric(value))
  value <- value[is.finite(value) & value >= lo & value <= hi]
  value - lo + if (continuous) 0 else 1
}

ggchord_focus_nested_intervals <- function(data, lo, hi, origin, caller,
                                           point_column = NULL, index_segments = FALSE,
                                           seq_id = NULL, continuous = FALSE) {
  if (is.null(data) || (is.data.frame(data) && !nrow(data))) return(data)
  if (!is.data.frame(data) || !all(c("start", "end") %in% names(data)) ||
      !is.numeric(data$start) || !is.numeric(data$end) ||
      any(!is.finite(data$start)) || any(!is.finite(data$end))) {
    ggchord_stop(caller, ": nested feature intervals must contain finite numeric start/end")
  }
  a <- data$start; b <- data$end
  lower <- pmin(a, b); upper <- pmax(a, b)
  keep <- upper >= lo & lower <= hi
  out <- as.data.frame(data[keep, , drop = FALSE], stringsAsFactors = FALSE)
  if (!is.null(seq_id) && "seq_id" %in% names(out) && nrow(out)) {
    if (!".source_seq_id" %in% names(out)) out$.source_seq_id <- as.character(out$seq_id)
    out$seq_id <- rep(as.character(seq_id), nrow(out))
  }
  a <- a[keep]; b <- b[keep]
  lower <- lower[keep]; upper <- upper[keep]
  clipped_lower <- pmax(lower, lo); clipped_upper <- pmin(upper, hi)
  shift <- if (continuous) 0 else 1
  if (!".source_start" %in% names(out)) out$.source_start <- a + origin - shift
  if (!".source_end" %in% names(out)) out$.source_end <- b + origin - shift
  out$.truncated_left <- (out$.truncated_left %||% rep(FALSE, nrow(out))) |
    clipped_lower > lower
  out$.truncated_right <- (out$.truncated_right %||% rep(FALSE, nrow(out))) |
    clipped_upper < upper
  out$start <- ifelse(a <= b, clipped_lower, clipped_upper) - lo + shift
  out$end <- ifelse(a <= b, clipped_upper, clipped_lower) - lo + shift
  if ("length_bp" %in% names(out)) {
    if (!".source_length_bp" %in% names(out)) out$.source_length_bp <- out$length_bp
    out$length_bp <- clipped_upper - clipped_lower + shift
  }
  if (!is.null(point_column) && point_column %in% names(out)) {
    for (i in seq_len(nrow(out))) {
      points <- out[[point_column]][[i]]
      inside <- is.finite(points) & points >= lo & points <= hi
      out[[point_column]][i] <- list(ggchord_focus_points(points, lo, hi, continuous))
      if ("boundary_styles" %in% names(out)) {
        out$boundary_styles[i] <- list(out$boundary_styles[[i]][inside])
      }
    }
  }
  out$.lo <- out$.hi <- NULL
  # The same parent can appear in multiple windows. Number its original
  # parts, not just those retained in this window.
  if (index_segments && !"segment_index" %in% names(out)) {
    out$segment_index <- unname(which(keep))
  }
  out
}

ggchord_focus_feature_parts <- function(row, lo, hi, origin, caller, seq_id = NULL,
                                       continuous = FALSE) {
  if ("segments" %in% names(row) && !is.null(row$segments[[1L]]) &&
      !is.data.frame(row$segments[[1L]])) {
    ggchord_stop(caller, ": segments must be a list-column of data frames")
  }
  has_segments <- "segments" %in% names(row) &&
    is.data.frame(row$segments[[1L]]) && nrow(row$segments[[1L]]) > 0L
  if (has_segments) {
    segments <- ggchord_focus_nested_intervals(
      row$segments[[1L]], lo, hi, origin, caller, index_segments = TRUE, seq_id = seq_id,
      continuous = continuous)
    if (!nrow(segments)) return(NULL)
    if (!"segment_type" %in% names(segments)) segments$segment_type <- "standard"
    if (!"color" %in% names(segments)) segments$color <- NA_character_
    if (all(segments$segment_type %in% "gap")) return(NULL)
    row$segments <- I(list(segments))
    if ("segment_count" %in% names(row)) row$segment_count <- nrow(segments)
    # These fields derive from segments. Keeping a cached run would overwrite
    # the new top-level interval with a stale coordinate during rendering.
    row$.feature_runs <- row$.feature_boundaries <- row$.feature_boundary_styles <- NULL
  } else if (".feature_runs" %in% names(row) &&
      is.data.frame(row$.feature_runs[[1L]])) {
    runs <- ggchord_focus_nested_intervals(row$.feature_runs[[1L]], lo, hi,
      origin, caller, point_column = "boundaries", continuous = continuous)
    if (!nrow(runs)) return(NULL)
    row$.feature_runs <- I(list(runs))
  }
  if ("cleavage_arrows" %in% names(row)) {
    row$cleavage_arrows <- I(list(ggchord_focus_points(row$cleavage_arrows[[1L]], lo, hi, continuous)))
  }
  if (!has_segments && ".feature_boundaries" %in% names(row)) {
    points <- row$.feature_boundaries[[1L]]
    inside <- is.finite(points) & points >= lo & points <= hi
    row$.feature_boundaries <- I(list(ggchord_focus_points(points, lo, hi, continuous)))
    if (".feature_boundary_styles" %in% names(row)) {
      row$.feature_boundary_styles <- I(list(row$.feature_boundary_styles[[1L]][inside]))
    }
  }
  row
}

ggchord_focus_tables <- function(
    seq_data,
    ribbon_data = NULL,
    feature_data = NULL,
    loci,
    expand = 0,
    boundary = c("trim", "drop")) {

  feature_data <- ggchord_normalize_feature_input(feature_data)

  caller <- "focus_ggchord_data()"
  boundary <- ggchord_match_arg(boundary)
  focus <- ggchord_focus_validate_loci(seq_data, loci, expand, caller)

  seq_index <- match(focus$.source_seq_id, as.character(seq_data$seq_id))
  shift <- ggchord_focus_origin_shift(seq_data, seq_index)
  dom_start <- ggchord_domain_start(seq_data$seq_id[seq_index], seq_data)
  source <- ggchord_focus_source(seq_data)
  source_origin <- source$origin[seq_index] + focus$.focus_start - dom_start
  seq_out <- as.data.frame(seq_data[seq_index, , drop = FALSE],
                           stringsAsFactors = FALSE)
  seq_out$.source_seq_id <- source$seq_id[seq_index]
  seq_out$.source_start <- seq_out$.source_origin <- source_origin
  seq_out$.source_end <- source$origin[seq_index] + focus$.focus_end - dom_start
  seq_out$.source_length <- source$length[seq_index]
  seq_out$.truncated_left <- source_origin > source$origin[seq_index]
  seq_out$.truncated_right <- ifelse(is.finite(seq_out$.source_length),
    seq_out$.source_end < source$origin[seq_index] + seq_out$.source_length - shift, NA)
  seq_out$.focus_start <- focus$.focus_start
  seq_out$.focus_end <- focus$.focus_end
  seq_out$.locus_row <- focus$.locus_row
  seq_out$seq_id <- focus$.output_accver
  seq_out$length <- focus$.focus_end - focus$.focus_start + shift
  seq_out$start <- NULL
  seq_out$end <- NULL
  if ("sequence" %in% names(seq_data)) {
    characters <- seq_data$sequence
    if (!is.character(characters) || anyNA(characters) ||
        any(nchar(characters, type = "chars") != seq_data$length))
      ggchord_stop(caller, ": sequence strings must match input lengths")
    if (any(focus$.focus_start != floor(focus$.focus_start)) ||
        any(focus$.focus_end != floor(focus$.focus_end)))
      ggchord_stop(caller, ": sequence strings require integer locus boundaries")
    seq_out$sequence <- substring(characters[seq_index], focus$.focus_start, focus$.focus_end)
  }

  feature_out <- NULL
  feature_kept <- ribbon_kept <- integer()
  if (!is.null(feature_data)) {
    required <- c("seq_id", "start", "end", "strand")
    if (!is.data.frame(feature_data) || any(!required %in% names(feature_data)) ||
        !is.numeric(feature_data$start) || !is.numeric(feature_data$end) ||
        any(!is.finite(feature_data$start)) || any(!is.finite(feature_data$end))) {
      ggchord_stop(caller, ": feature_data must contain seq_id, numeric start/end, and strand")
    }
    hits <- ggchord_track_window_hits(as.character(feature_data$seq_id),
      pmin(feature_data$start, feature_data$end), pmax(feature_data$start, feature_data$end),
      focus$.source_seq_id, focus$.focus_start, focus$.focus_end, boundary)
    feature_kept <- hits$input
    window <- hits$window
    # Nested geometry retains its specialized clipping logic. Ordinary
    # intervals never pass through a per-observation data frame.
    nested <- intersect(c("segments", ".feature_runs", ".feature_boundaries",
      "cleavage_arrows"), names(feature_data))
    feature_out <- if (length(nested)) {
      as.data.frame(feature_data[feature_kept, , drop = FALSE], stringsAsFactors = FALSE)
    } else ggchord_focus_gather(feature_data, feature_kept)
    if (length(nested) && nrow(feature_out)) {
      rows <- lapply(seq_len(nrow(feature_out)), function(i) {
        j <- window[i]
        ggchord_focus_feature_parts(feature_out[i, , drop = FALSE], focus$.focus_start[j],
          focus$.focus_end[j], source$origin[seq_index[j]], caller,
          seq_id = focus$.output_accver[j], continuous = shift[j] == 0L)
      })
      keep <- !vapply(rows, is.null, logical(1))
      feature_kept <- feature_kept[keep]
      window <- window[keep]
      feature_out <- ggchord_rbind_fill(rows[keep])
    }
    if (length(feature_kept)) {
      a <- feature_data$start[feature_kept]
      b <- feature_data$end[feature_kept]
      lo <- focus$.focus_start[window]
      hi <- unname(focus$.focus_end[window])
      clipped_start <- pmax(pmin(a, b), lo)
      clipped_end <- pmin(pmax(a, b), hi)
      input_seq <- seq_index[window]
      origin <- source$origin[input_seq]
      feature_out$seq_id <- focus$.output_accver[window]
      feature_out$start <- ifelse(a <= b, clipped_start, clipped_end) - lo + shift[window]
      feature_out$end <- ifelse(a <= b, clipped_end, clipped_start) - lo + shift[window]
      feature_out$.source_start <- ggchord_track_source_values(feature_out$.source_start, a + origin - dom_start[window])
      feature_out$.source_end <- ggchord_track_source_values(feature_out$.source_end, b + origin - dom_start[window])
      feature_out$.source_seq_id <- source$seq_id[input_seq]
      feature_out$.source_origin <- source_origin[window]
      feature_out$.truncated_left <- ggchord_track_truncated(feature_out$.truncated_left) |
        clipped_start > pmin(a, b)
      feature_out$.truncated_right <- ggchord_track_truncated(feature_out$.truncated_right) |
        clipped_end < pmax(a, b)
      feature_out$.source_row <- ggchord_track_source_values(feature_out$.source_row, feature_kept)
      feature_out$.locus_row <- focus$.locus_row[window]
      rownames(feature_out) <- ggchord_focus_row_names(feature_data, feature_kept)
      # Match the previous multi-row assembly's table attributes. The caller
      # rebuilds the derived evidence from the original keyed source table.
      if (nrow(feature_out) > 1L)
        attributes(feature_out) <- attributes(feature_out)[c("names", "row.names", "class")]
    } else {
      empty <- feature_data[0, , drop = FALSE]
      empty$.source_seq_id <- character(0)
      empty$.source_start <- empty$.source_end <- empty$.source_origin <- numeric()
      empty$.truncated_left <- empty$.truncated_right <- logical()
      empty$.source_row <- integer(0)
      empty$.locus_row <- integer(0)
      feature_out <- empty
    }
  }

  ribbon_out <- NULL
  if (!is.null(ribbon_data)) {
    pairs <- ggchord_focus_link_window_pairs(ribbon_data$seq_id, ribbon_data$start, ribbon_data$end,
      ribbon_data$seq_id2, ribbon_data$start2, ribbon_data$end2,
      focus$.source_seq_id, focus$.focus_start, focus$.focus_end, boundary)
    i <- pairs$input
    first <- pairs$first
    second <- pairs$second
    q <- ggchord_focus_interval(ribbon_data$start[i], ribbon_data$end[i],
      focus$.focus_start[first], focus$.focus_end[first])
    t <- ggchord_focus_interval(ribbon_data$start2[i], ribbon_data$end2[i],
      focus$.focus_start[second], focus$.focus_end[second])
    enter <- pmax(q$start, t$start)
    exit <- pmin(q$end, t$end)
    keep <- which(enter <= exit)
    ribbon_kept <- i[keep]
    first <- first[keep]
    second <- second[keep]
    enter <- unname(enter[keep])
    exit <- unname(exit[keep])
    if (length(ribbon_kept)) {
      ribbon_out <- ggchord_focus_gather(ribbon_data, ribbon_kept)
      for (side in c("q", "s")) {
        window <- if (side == "q") first else second
        input_seq <- seq_index[window]
        id <- ggchord_endpoint_field(side, "seq_id")
        start <- ggchord_endpoint_field(side, "start")
        end <- ggchord_endpoint_field(side, "end")
        a <- as.numeric(ribbon_out[[start]])
        b <- as.numeric(ribbon_out[[end]])
        projected_start <- a + enter * (b - a)
        projected_end <- a + exit * (b - a)
        for (field in c(start, end)) {
          name <- paste0(".source_", field)
          original <- if (field == start) a else b
          ribbon_out[[name]] <- ggchord_track_source_values(ribbon_out[[name]],
            original + source$origin[input_seq] - shift[window])
        }
        ribbon_out[[id]] <- focus$.output_accver[window]
        local_start <- projected_start - focus$.focus_start[window] + shift[window]
        local_end <- projected_end - focus$.focus_start[window] + shift[window]
        discrete <- shift[window] == 1L
        local_start[discrete] <- round(local_start[discrete])
        local_end[discrete] <- round(local_end[discrete])
        ribbon_out[[start]] <- local_start
        ribbon_out[[end]] <- local_end
        ribbon_out[[paste0(".source_", id)]] <- source$seq_id[input_seq]
        ribbon_out[[paste0(".", side, "source_origin")]] <- source_origin[window]
        left <- paste0(".", side, "truncated_left")
        right <- paste0(".", side, "truncated_right")
        ribbon_out[[left]] <- ggchord_track_truncated(ribbon_out[[left]]) |
          pmin(projected_start, projected_end) > pmin(a, b)
        ribbon_out[[right]] <- ggchord_track_truncated(ribbon_out[[right]]) |
          pmax(projected_start, projected_end) < pmax(a, b)
      }
      clipped <- enter > 0 | exit < 1
      ribbon_out$.alignment_clipped <- ggchord_track_truncated(ribbon_out$.alignment_clipped) | clipped
      ribbon_out$.alignment_projection <- ifelse(ribbon_out$.alignment_clipped, "linear", "unchanged")
      ribbon_out$.length_estimated <- ggchord_track_truncated(ribbon_out$.length_estimated) |
        (clipped & "alignment_length" %in% names(ribbon_out))
      for (field in intersect(c("alignment_length", "identity_pct"), names(ribbon_out))) {
        original <- paste0(".source_", field)
        ribbon_out[[original]] <- ggchord_track_source_values(ribbon_out[[original]], ribbon_out[[field]])
      }
      if ("alignment_length" %in% names(ribbon_out))
        ribbon_out$alignment_length <- pmax(1, round(ribbon_out$alignment_length * (exit - enter)))
      ribbon_out$.source_row <- ggchord_track_source_values(ribbon_out$.source_row, ribbon_kept)
      ribbon_out$.query_locus_row <- focus$.locus_row[first]
      ribbon_out$.subject_locus_row <- focus$.locus_row[second]
      rownames(ribbon_out) <- ggchord_focus_row_names(ribbon_data, ribbon_kept)
      if (nrow(ribbon_out) > 1L)
        attributes(ribbon_out) <- attributes(ribbon_out)[c("names", "row.names", "class")]
    } else {
      empty <- ribbon_data[0, , drop = FALSE]
      empty$.source_row <- integer(0)
      for (end in c("q", "s")) {
        empty[[paste0(".source_", ggchord_endpoint_field(end, "seq_id"))]] <- character()
        for (coordinate in c("start", "end")) {
          empty[[paste0(".source_", ggchord_endpoint_field(end, coordinate))]] <- numeric()
        }
        empty[[paste0(".", end, "source_origin")]] <- numeric()
        empty[[paste0(".", end, "truncated_left")]] <- logical()
        empty[[paste0(".", end, "truncated_right")]] <- logical()
      }
      empty$.alignment_clipped <- empty$.length_estimated <- logical()
      empty$.alignment_projection <- character()
      if ("alignment_length" %in% names(empty)) empty$.source_alignment_length <- numeric()
      if ("identity_pct" %in% names(empty)) empty$.source_identity_pct <- numeric()
      empty$.query_locus_row <- integer(0)
      empty$.subject_locus_row <- integer(0)
      ribbon_out <- empty
    }
  }

  list(
    seq_data = seq_out,
    ribbon_data = ribbon_out,
    feature_data = feature_out,
    loci = focus,
    report = data.frame(
      component = c("sequence", "ribbon", "feature"),
      input_rows = c(nrow(seq_data), if (is.null(ribbon_data)) 0L else nrow(ribbon_data),
                     if (is.null(feature_data)) 0L else nrow(feature_data)),
      output_rows = c(nrow(seq_out), if (is.null(ribbon_out)) 0L else nrow(ribbon_out),
                      if (is.null(feature_out)) 0L else nrow(feature_out)),
      retained_input_rows = c(length(unique(seq_index)), length(unique(ribbon_kept)),
        length(unique(feature_kept))),
      dropped_input_rows = c(nrow(seq_data) - length(unique(seq_index)),
        if (is.null(ribbon_data)) 0L else nrow(ribbon_data) - length(unique(ribbon_kept)),
        if (is.null(feature_data)) 0L else nrow(feature_data) - length(unique(feature_kept))),
      truncated_output_rows = c(sum(seq_out$.truncated_left | seq_out$.truncated_right,
        na.rm = TRUE), if (is.null(ribbon_out)) 0L else sum(ribbon_out$.alignment_clipped),
        if (is.null(feature_out)) 0L else sum(feature_out$.truncated_left | feature_out$.truncated_right)),
      projection = c("source_coordinates", "linear_display", "source_coordinates"),
      boundary = boundary,
      stringsAsFactors = FALSE
    )
  )
}
