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
  lens <- setNames(as.numeric(seq_data$length), seq_ids)
  out$.source_seq_id <- out$seq_id
  out$.focus_start <- pmax(1, pmin(out$start, out$end) - expand)
  out$.focus_end <- pmin(lens[out$seq_id], pmax(out$start, out$end) + expand)
  if (any(out$.focus_end < out$.focus_start)) {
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

ggchord_focus_interval <- function(a, b, lo, hi) {
  if (a == b) {
    if (a >= lo && a <= hi) return(c(0, 1))
    return(NULL)
  }
  t <- sort(c((lo - a) / (b - a), (hi - a) / (b - a)))
  range <- c(max(0, t[1]), min(1, t[2]))
  if (range[2] < range[1]) NULL else range
}

# Focus transforms genomic coordinates, including nested annotation tables.
# Provenance is kept separately so repeated focusing still maps back to the
# original sequence rather than treating the previous window as a new genome.
ggchord_focus_source <- function(seq_data) {
  number <- function(name, fallback) {
    value <- seq_data[[name]]
    if (is.null(value)) return(fallback)
    value <- as.numeric(value)
    ifelse(is.finite(value), value, fallback)
  }
  origin <- number("source_origin", number(".source_origin",
    number(".source_start", number(".focus_start", rep(1, nrow(seq_data))))))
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
  data.frame(window_id = windows$.output_accver,
    window_seq_id = root$seq_id[at],
    window_start = root$origin[at] + windows$.focus_start - 1,
    window_end = root$origin[at] + windows$.focus_end - 1)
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

ggchord_focus_original <- function(row, name, fallback) {
  value <- row[[name]]
  if (is.numeric(value) && length(value) == 1L && is.finite(value)) value else fallback
}

ggchord_focus_points <- function(value, lo, hi) {
  value <- suppressWarnings(as.numeric(value))
  value <- value[is.finite(value) & value >= lo & value <= hi]
  value - lo + 1
}

ggchord_focus_nested_intervals <- function(data, lo, hi, origin, caller,
                                           point_column = NULL, index_segments = FALSE,
                                           seq_id = NULL) {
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
  if (!".source_start" %in% names(out)) out$.source_start <- a + origin - 1
  if (!".source_end" %in% names(out)) out$.source_end <- b + origin - 1
  out$.truncated_left <- (out$.truncated_left %||% rep(FALSE, nrow(out))) |
    clipped_lower > lower
  out$.truncated_right <- (out$.truncated_right %||% rep(FALSE, nrow(out))) |
    clipped_upper < upper
  out$start <- ifelse(a <= b, clipped_lower, clipped_upper) - lo + 1
  out$end <- ifelse(a <= b, clipped_upper, clipped_lower) - lo + 1
  if ("length_bp" %in% names(out)) {
    if (!".source_length_bp" %in% names(out)) out$.source_length_bp <- out$length_bp
    out$length_bp <- clipped_upper - clipped_lower + 1
  }
  if (!is.null(point_column) && point_column %in% names(out)) {
    for (i in seq_len(nrow(out))) {
      points <- out[[point_column]][[i]]
      inside <- is.finite(points) & points >= lo & points <= hi
      out[[point_column]][i] <- list(ggchord_focus_points(points, lo, hi))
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

ggchord_focus_feature_parts <- function(row, lo, hi, origin, caller, seq_id = NULL) {
  if ("segments" %in% names(row) && !is.null(row$segments[[1L]]) &&
      !is.data.frame(row$segments[[1L]])) {
    ggchord_stop(caller, ": segments must be a list-column of data frames")
  }
  has_segments <- "segments" %in% names(row) &&
    is.data.frame(row$segments[[1L]]) && nrow(row$segments[[1L]]) > 0L
  if (has_segments) {
    segments <- ggchord_focus_nested_intervals(
      row$segments[[1L]], lo, hi, origin, caller, index_segments = TRUE, seq_id = seq_id)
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
      origin, caller, point_column = "boundaries")
    if (!nrow(runs)) return(NULL)
    row$.feature_runs <- I(list(runs))
  }
  if ("cleavage_arrows" %in% names(row)) {
    row$cleavage_arrows <- I(list(ggchord_focus_points(row$cleavage_arrows[[1L]], lo, hi)))
  }
  if (!has_segments && ".feature_boundaries" %in% names(row)) {
    points <- row$.feature_boundaries[[1L]]
    inside <- is.finite(points) & points >= lo & points <= hi
    row$.feature_boundaries <- I(list(ggchord_focus_points(points, lo, hi)))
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
  source <- ggchord_focus_source(seq_data)
  source_origin <- source$origin[seq_index] + focus$.focus_start - 1
  seq_out <- as.data.frame(seq_data[seq_index, , drop = FALSE],
                           stringsAsFactors = FALSE)
  seq_out$.source_seq_id <- source$seq_id[seq_index]
  seq_out$.source_start <- seq_out$.source_origin <- source_origin
  seq_out$.source_end <- source$origin[seq_index] + focus$.focus_end - 1
  seq_out$.source_length <- source$length[seq_index]
  seq_out$.truncated_left <- source_origin > 1
  seq_out$.truncated_right <- ifelse(is.finite(seq_out$.source_length),
    seq_out$.source_end < seq_out$.source_length, NA)
  seq_out$.focus_start <- focus$.focus_start
  seq_out$.focus_end <- focus$.focus_end
  seq_out$.locus_row <- focus$.locus_row
  seq_out$seq_id <- focus$.output_accver
  seq_out$length <- focus$.focus_end - focus$.focus_start + 1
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
    pieces <- list()
    for (i in seq_len(nrow(feature_data))) {
      hits <- which(focus$.source_seq_id == as.character(feature_data$seq_id[i]))
      if (!length(hits)) next
      a <- feature_data$start[i]
      b <- feature_data$end[i]
      glo <- min(a, b)
      ghi <- max(a, b)
      for (j in hits) {
        lo <- focus$.focus_start[j]
        hi <- focus$.focus_end[j]
        keep <- if (boundary == "drop") glo >= lo && ghi <= hi else {
          ghi >= lo && glo <= hi
        }
        if (!keep) next
        clipped <- c(max(glo, lo), min(ghi, hi))
        row <- as.data.frame(feature_data[i, , drop = FALSE],
                             stringsAsFactors = FALSE)
        input_seq <- seq_index[j]
        row <- ggchord_focus_feature_parts(row, lo, hi, source$origin[input_seq], caller,
          seq_id = focus$.output_accver[j])
        if (is.null(row)) next
        row$seq_id <- focus$.output_accver[j]
        if (a <= b) {
          row$start <- clipped[1] - lo + 1
          row$end <- clipped[2] - lo + 1
        } else {
          row$start <- clipped[2] - lo + 1
          row$end <- clipped[1] - lo + 1
        }
        row$.source_start <- ggchord_focus_original(row, ".source_start",
          a + source$origin[input_seq] - 1)
        row$.source_end <- ggchord_focus_original(row, ".source_end",
          b + source$origin[input_seq] - 1)
        row$.source_seq_id <- source$seq_id[input_seq]
        row$.source_origin <- source_origin[j]
        row$.truncated_left <- isTRUE(row$.truncated_left) || clipped[1L] > glo
        row$.truncated_right <- isTRUE(row$.truncated_right) || clipped[2L] < ghi
        row$.source_row <- ggchord_focus_original(row, ".source_row", i)
        row$.locus_row <- focus$.locus_row[j]
        pieces[[length(pieces) + 1L]] <- row
        feature_kept <- c(feature_kept, i)
      }
    }
    feature_out <- if (length(pieces)) ggchord_rbind_fill(pieces) else {
      empty <- feature_data[0, , drop = FALSE]
      empty$.source_seq_id <- character(0)
      empty$.source_start <- empty$.source_end <- empty$.source_origin <- numeric()
      empty$.truncated_left <- empty$.truncated_right <- logical()
      empty$.source_row <- integer(0)
      empty$.locus_row <- integer(0)
      empty
    }
  }

  ribbon_out <- NULL
  if (!is.null(ribbon_data)) {
    pieces <- list()
    for (i in seq_len(nrow(ribbon_data))) {
      qhits <- which(focus$.source_seq_id == as.character(ribbon_data$seq_id[i]))
      shits <- which(focus$.source_seq_id == as.character(ribbon_data$seq_id2[i]))
      if (!length(qhits) || !length(shits)) next
      for (qj in qhits) for (sj in shits) {
        qr <- ggchord_focus_interval(
          ribbon_data$start[i], ribbon_data$end[i],
          focus$.focus_start[qj], focus$.focus_end[qj]
        )
        sr <- ggchord_focus_interval(
          ribbon_data$start2[i], ribbon_data$end2[i],
          focus$.focus_start[sj], focus$.focus_end[sj]
        )
        if (is.null(qr) || is.null(sr)) next
        tr <- if (boundary == "drop") {
          if (qr[1] > 0 || qr[2] < 1 || sr[1] > 0 || sr[2] < 1) next
          c(0, 1)
        } else {
          c(max(qr[1], sr[1]), min(qr[2], sr[2]))
        }
        if (tr[2] < tr[1]) next
        row <- as.data.frame(ribbon_data[i, , drop = FALSE],
                             stringsAsFactors = FALSE)
        qcoord <- ribbon_data$start[i] + tr *
          (ribbon_data$end[i] - ribbon_data$start[i])
        scoord <- ribbon_data$start2[i] + tr *
          (ribbon_data$end2[i] - ribbon_data$start2[i])
        row$seq_id <- focus$.output_accver[qj]
        row$seq_id2 <- focus$.output_accver[sj]
        row$start <- round(qcoord[1] - focus$.focus_start[qj] + 1)
        row$end <- round(qcoord[2] - focus$.focus_start[qj] + 1)
        row$start2 <- round(scoord[1] - focus$.focus_start[sj] + 1)
        row$end2 <- round(scoord[2] - focus$.focus_start[sj] + 1)
        query_source <- seq_index[qj]; subject_source <- seq_index[sj]
        for (end in c("q", "s")) {
          source_seq <- if (end == "q") query_source else subject_source
          locus_row <- if (end == "q") qj else sj
          original <- as.numeric(ribbon_data[i, ggchord_endpoint_field(end, c("start", "end"))])
          projected <- if (end == "q") qcoord else scoord
          for (coordinate in c("start", "end")) {
            name <- paste0(".source_", ggchord_endpoint_field(end, coordinate))
            row[[name]] <- ggchord_focus_original(row, name,
              original[if (coordinate == "start") 1L else 2L] +
                source$origin[source_seq] - 1)
          }
          row[[paste0(".source_", ggchord_endpoint_field(end, "seq_id"))]] <- source$seq_id[source_seq]
          row[[paste0(".", end, "source_origin")]] <- source_origin[locus_row]
          row[[paste0(".", end, "truncated_left")]] <-
            isTRUE(row[[paste0(".", end, "truncated_left")]]) ||
              min(projected) > min(original)
          row[[paste0(".", end, "truncated_right")]] <-
            isTRUE(row[[paste0(".", end, "truncated_right")]]) ||
              max(projected) < max(original)
        }
        clipped <- tr[1L] > 0 || tr[2L] < 1
        row$.alignment_clipped <- isTRUE(row$.alignment_clipped) || clipped
        row$.alignment_projection <- if (row$.alignment_clipped) "linear" else "unchanged"
        row$.length_estimated <- isTRUE(row$.length_estimated) ||
          (clipped && "alignment_length" %in% names(ribbon_data))
        if ("alignment_length" %in% names(ribbon_data)) {
          row$.source_alignment_length <- ggchord_focus_original(row,
            ".source_alignment_length", ribbon_data$alignment_length[i])
        }
        if ("identity_pct" %in% names(ribbon_data)) {
          row$.source_identity_pct <- ggchord_focus_original(row, ".source_identity_pct", ribbon_data$identity_pct[i])
        }
        if ("alignment_length" %in% names(ribbon_data)) row$alignment_length <- max(1, round(ribbon_data$alignment_length[i] * diff(tr)))
        row$.source_row <- ggchord_focus_original(row, ".source_row", i)
        row$.query_locus_row <- focus$.locus_row[qj]
        row$.subject_locus_row <- focus$.locus_row[sj]
        pieces[[length(pieces) + 1L]] <- row
        ribbon_kept <- c(ribbon_kept, i)
      }
    }
    ribbon_out <- if (length(pieces)) ggchord_rbind_fill(pieces) else {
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
      empty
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
