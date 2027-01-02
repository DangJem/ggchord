ggchord_link_orientation <- function(data, caller = "link") {
  n <- nrow(data)
  q <- as.character(data[["strand"]] %||% rep(".", n))
  s <- as.character(data[["strand2"]] %||% rep(".", n))
  known <- q %in% c("+", "-") & s %in% c("+", "-")
  orientation <- if (!n) character() else ifelse(known, ifelse(q == s, "same", "opposite"), "unknown")
  # Unknown codes supply no evidence. Check all declarations before the
  # existing orientation_known mask, not just the first available column.
  for (field in intersect("direction", names(data))) {
    value <- data[[field]]
    if (!is.atomic(value) || !is.null(dim(value)) || length(value) != n)
      ggchord_stop(caller, ": ", field, " must be a vector with one value per row")
    explicit <- as.character(value)
    declared <- unname(c(same = "same", forward = "same", "+" = "same", "1" = "same",
      reverse = "opposite", opposite = "opposite", "-" = "opposite", "-1" = "opposite")[explicit])
    invalid <- !is.na(explicit) & !explicit %in% c("", ".", "?", "*", "0", "unknown") & is.na(declared)
    if (any(invalid)) ggchord_stop(caller, ": invalid relative direction")
    conflict <- !is.na(declared) & orientation != "unknown" & orientation != declared
    if (any(known & conflict))
      ggchord_stop(caller, ": relative direction conflicts with strand/strand2")
    orientation[!is.na(declared)] <- declared[!is.na(declared)]
  }
  known_orientation <- data[["orientation_known"]]
  if (!is.null(known_orientation)) {
    if (!is.logical(known_orientation)) ggchord_stop(caller, ": orientation_known must be logical")
    orientation[known_orientation %in% FALSE] <- "unknown"
  }
  orientation
}

ggchord_link_axis_pair <- function(value, caller, argument, positive_integer = FALSE) {
  if (!is.numeric(value) || !(length(value) %in% 1:2) || any(!is.finite(value)) ||
      any(value < 0) || (positive_integer && any(value < 1 | value != floor(value))))
    ggchord_stop(caller, ": invalid ", argument)
  if (length(value) == 1L && is.null(names(value))) return(setNames(rep(value, 2L), c("q", "s")))
  if (!setequal(names(value), c("q", "s"))) ggchord_stop(caller, ": ", argument, " must name q and s")
  value[c("q", "s")]
}

ggchord_link_group_columns <- function(data, group_by, caller) {
  if (is.null(group_by)) return(NULL)
  if (!is.character(group_by) || anyDuplicated(group_by) || any(!group_by %in% names(data)))
    ggchord_stop(caller, ": group_by must name distinct columns")
  data[group_by]
}

ggchord_link_pair_group <- function(data, orientation, group = NULL) {
  a <- list(data$seq_id, data$seq_id2, data[["strand"]] %||% rep(".", nrow(data)),
    data[["strand2"]] %||% rep(".", nrow(data)), orientation)
  if (!is.null(group)) a <- c(a, if (is.list(group)) unname(as.list(group)) else list(group))
  if (any(lengths(a) != nrow(data))) ggchord_stop("link grouping: groups must align with rows")
  # Length prefixing keeps user-supplied IDs and missing group keys distinct.
  keys <- lapply(a, function(x) {
    # Display labels can collapse distinct doubles or sub-second instants.
    # Encode exact equivalence within the column before composing the tuple.
    if (is.double(x) && (!is.object(x) || identical(class(x), "Date") ||
        identical(class(x), c("POSIXct", "POSIXt")))) {
      values <- unclass(x)
      x <- match(values, values)
    }
    x <- as.character(x)
    ifelse(is.na(x), "-1:", paste0(nchar(x, type = "bytes"), ":", x))
  })
  do.call(paste0, keys)
}

# Compute floor(((start - 1) + (end - 1)) * bins / (2 * size))
# when the direct numerator may exceed binary64's exact integer range.
# At each binary digit of bins, keep (quotient, remainder) for each
# endpoint separately. Comparing before addition keeps every selected
# remainder below size without ever rounding a large absolute midpoint.
ggchord_large_link_cells <- function(first, last, size, bins) {
  x <- c(first, last) - 1
  scale <- c(size, size)
  bits <- logical()
  while (bins > 0) {
    half <- floor(bins / 2)
    bits <- c(bins != 2 * half, bits)
    bins <- half
  }
  q <- r <- numeric(length(x))
  for (bit in bits) {
    gap <- scale - r
    carry <- r >= gap
    r <- ifelse(carry, r - gap, r + r)
    q <- 2 * q + carry
    if (bit) {
      gap <- scale - x
      carry <- r >= gap
      r <- ifelse(carry, r - gap, r + x)
      q <- q + carry
    }
  }
  # Average the two quotients without adding them at full magnitude.
  # Their odd parts plus a carry from both residues may add one cell.
  i <- seq_along(first)
  j <- i + length(first)
  half <- floor(q / 2)
  odd <- q - 2 * half
  carry <- r[i] >= size - r[j]
  half[i] + half[j] + (odd[i] + odd[j] + carry >= 2)
}

ggchord_link_bins <- function(data, sequences, bins, weight = NULL, group = NULL,
                              caller = "link bins") {
  bins <- ggchord_link_axis_pair(bins, caller, "bins", positive_integer = TRUE)
  if (any(bins > 2^53 - 1))
    ggchord_stop(caller, ": bins must be positive exact integers no greater than 2^53 - 1")
  weight <- weight %||% rep(1, nrow(data))
  if (!is.numeric(weight) || length(weight) != nrow(data) || any(!is.finite(weight) | weight < 0))
    ggchord_stop(caller, ": weight must provide a finite nonnegative number per record")
  sequences <- as_ggchord_seq(sequences)
  validate_ggchord_data(data, role = "interval_link", sequences = sequences, action = "error",
    checks = c("schema", "coordinates", "units", "references"))
  ggchord_require_columns(data, ggchord_ribbon_required_columns(), caller)
  direction <- ggchord_link_orientation(data, caller)
  domains <- ggchord_domain_types(sequences, caller)
  axis_bins <- function(side) {
    ids <- data[[ggchord_endpoint_field(side, "seq_id")]]
    source <- match(ids, sequences$seq_id)
    length <- sequences$length[source]
    # Promote before addition: two valid integer coordinates can overflow.
    first <- as.double(data[[ggchord_endpoint_field(side, "start")]])
    last <- as.double(data[[ggchord_endpoint_field(side, "end")]])
    count <- bins[[side]]
    domain <- unname(domains[as.character(ids)])
    point <- ggchord_is_point_domain(domain)
    bin_span <- length / count
    cell <- numeric(length(first))
    # Continuous intervals have no preceding source cell. Locate the midpoint
    # in the half-open bins, with the reference's final endpoint in the last bin.
    if (any(point)) {
      size <- length[point]
      pt_origin <- ggchord_domain_start(ids[point], sequences)
      midpoint <- (first[point] + (last[point] - first[point]) / 2) - pt_origin
      k <- floor(midpoint / size * count)
      # Compare the adjacent represented boundaries to correct a quotient
      # rounded across an integer.
      k <- k - (midpoint < (k / count) * size)
      k <- k + (k < count & midpoint >= ((k + 1) / count) * size)
      cell[point] <- k
    }
    # For integer endpoints with exact half-steps, avoid dividing by a
    # rounded cell width. Use quotient/remainder arithmetic only when needed.
    discrete <- which(!point)
    if (length(discrete)) {
      midpoint <- (first[discrete] + last[discrete]) / 2
      numerator <- (midpoint - 1) * 2 * count
      denominator <- 2 * length[discrete]
      exact <- is.finite(numerator) & numerator < 2^53 & midpoint < 2^52
      k <- floor(numerator / denominator)
      # A floating quotient rounded up to an integer must still satisfy k*d <= n.
      k <- k - (k * denominator > numerator)
      if (any(!exact)) {
        rows <- discrete[!exact]
        k[!exact] <- ggchord_large_link_cells(first[rows], last[rows],
          length[rows], count)
      }
      cell[discrete] <- k
    }
    index <- pmin(count, cell + 1)
    list(index = index, span = bin_span, domain_type = domain)
  }
  q <- axis_bins("q")
  s <- axis_bins("s")
  pair <- ggchord_link_pair_group(data, direction, group)
  data.frame(qbin = q$index, sbin = s$index, area = q$span * s$span,
    q_domain_type = q$domain_type, s_domain_type = s$domain_type, weight = weight, direction = direction,
    # Formatting a large index with default display precision can merge adjacent cells.
    pair_group = pair, bin_group = if (nrow(data))
      paste(pair, sprintf("%.0f", q$index), sprintf("%.0f", s$index), sep = "/") else character())
}

ggchord_link_source_members <- function(data) {
  data[["source_members"]] %||% as.list(data[[".source_row"]] %||% seq_len(nrow(data)))
}

# A cluster link has two endpoint feature lists but represents one relationship.
ggchord_link_member_entries <- function(member) {
  if (is.atomic(member)) return(as.list(member[!is.na(member)]))
  if (all(c("query", "subject") %in% names(member))) return(list(member))
  Filter(function(x) length(x) && !(is.atomic(x) && length(x) == 1L && is.na(x)), as.list(member))
}

ggchord_link_identified_counts <- function(data) {
  members <- data[["source_members"]]
  if (is.null(members))
    return(as.integer(!is.na(data[[".source_row"]] %||% seq_len(nrow(data)))))
  locations <- data[["source_member_locations"]]
  vapply(seq_len(nrow(data)), function(i) {
    known <- locations[[i]]
    if (is.data.frame(known)) return(length(ggchord_link_member_entries(known$member)))
    # A local row number is not a global identity. Preserve the multiplicity
    # of anonymous observations through a second aggregation.
    if (is.atomic(members[[i]])) return(sum(!is.na(members[[i]])))
    length(unique(ggchord_link_member_entries(members[[i]])))
  }, integer(1))
}

ggchord_link_member_counts <- function(data, identified = ggchord_link_identified_counts(data)) {
  counts <- pmax(1L, identified)
  supplied <- data[["n_members"]]
  if (is.numeric(supplied)) {
    valid <- is.finite(supplied) & supplied >= 1 & supplied == floor(supplied)
    counts[valid] <- pmax(counts[valid], supplied[valid])
  }
  counts
}

ggchord_link_is_summary <- function(data, counts = ggchord_link_member_counts(data)) {
  summary <- counts > 1
  for (field in c("is_summary", "aggregated")) {
    marker <- data[[field]]
    if (!is.null(marker)) summary <- summary | marker %in% TRUE
  }
  summary
}

ggchord_link_member_locations <- function(data, members, groups) {
  fields <- intersect(c(".source_file", ".source_token", ".source_input", ".source_line", ".source_record",
    "source_block", "source_segment"), names(data))
  existing <- data[["source_member_locations"]]
  if (is.null(existing) && (!length(fields) || all(lengths(groups) <= 1L))) return(NULL)
  # A nullable metadata column can be added while combining input tables.
  # Its presence alone cannot turn a local row number into a shared address.
  distinct_locations <- function(records) {
    duplicate <- duplicated(records)
    if (!any(duplicate)) return(records)
    anonymous <- duplicate
    for (field in setdiff(names(records), "member")) {
      value <- records[[field]]
      if (!is.atomic(value) || !is.null(dim(value))) return(unique(records))
      empty <- is.na(value)
      if (is.character(value) || is.factor(value))
        empty <- empty | !nzchar(trimws(as.character(value)))
      anonymous <- anonymous & empty
    }
    # Keep the existing policy for structured members and explicit addresses.
    if (any(anonymous) && "member" %in% names(records)) {
      local <- records[["member"]][anonymous]
      duplicate[anonymous] <- !vapply(local, function(x)
        is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))
    }
    records[!duplicate, , drop = FALSE]
  }
  if (is.null(existing) && all(lengths(members) == 1L)) {
    records <- data[fields]
    records$member <- I(as.list(members))
    return(lapply(groups, function(i) {
      if (length(i) > 1L) distinct_locations(records[i, , drop = FALSE])
    }))
  }
  source <- function(i) {
    if (is.data.frame(existing[[i]])) return(existing[[i]])
    entries <- ggchord_link_member_entries(members[[i]])
    if (!length(entries)) entries <- list(NA_integer_)
    value <- data[rep.int(i, length(entries)), fields, drop = FALSE]
    value$member <- I(entries)
    value
  }
  lapply(groups, function(i) {
    if (length(i) == 1L) return(existing[[i]])
    distinct_locations(ggchord_rbind_fill(lapply(i, source)))
  })
}

ggchord_summarize_link_groups <- function(data, groups, weight = NULL,
    extra_columns = "consistent", identity_summary = "none", input = data) {
  member <- ggchord_link_source_members(data)
  identified <- ggchord_link_identified_counts(data)
  counts <- ggchord_link_member_counts(data, identified)
  summary <- ggchord_link_is_summary(data, counts)
  locations <- ggchord_link_member_locations(data, member, groups)
  n <- lengths(groups)
  bounds <- list(start = min, end = max, start2 = min, end2 = max)
  coordinates <- names(bounds)
  geometry <- c("seq_id", "seq_id2", coordinates, "strand", "strand2", "direction",
    "relative_strand", "orientation_known", "domain_type", "domain_type2")
  original <- setdiff(names(data), c(geometry, "source_members", "source_member_locations",
    "n_members", "sum_weight", "is_summary"))
  for (column in original) {
    x <- data[[column]]
    if (!is.null(dim(x)) && !(is.matrix(x) && is.atomic(x) && !is.raw(x)))
      ggchord_stop("link summary: unsupported metadata shape in ", column,
        "; supply an atomic matrix that supports missing values or a list column")
  }
  result <- data[vapply(groups, `[`, integer(1), 1L), , drop = FALSE]
  if (!is.null(locations)) result$source_member_locations <- I(locations)
  result$source_members <- I(lapply(seq_along(groups), function(j) {
    i <- groups[[j]]
    if (length(i) == 1L) return(member[[i]])
    # Complete source locations have already been deduplicated. Bare row
    # numbers can restart in every independently converted input table.
    entries <- if (!is.null(locations)) ggchord_link_member_entries(locations[[j]]$member) else
      do.call(c, lapply(member[i], ggchord_link_member_entries))
    if (all(vapply(entries, is.atomic, logical(1)))) return(unlist(entries, use.names = FALSE))
    if (is.null(locations)) unique(entries) else entries
  }))
  # Distinct input rows still count when they have no known member IDs.
  # An earlier aggregate may also declare more observations than it identifies.
  additional <- counts - identified
  result$n_members <- vapply(seq_along(groups), function(j) {
    i <- groups[[j]]
    if (length(i) == 1L) return(counts[i])
    length(ggchord_link_member_entries(result$source_members[[j]])) + sum(additional[i])
  }, numeric(1))
  if (all(result$n_members <= .Machine$integer.max)) result$n_members <- as.integer(result$n_members)
  result$is_summary <- n > 1L | result$n_members > 1 |
    vapply(groups, function(i) any(summary[i]), logical(1))
  if (!is.null(weight)) result$sum_weight <- vapply(groups, function(i) sum(weight[i]), numeric(1))
  # Intervals on both references are stored in ascending source coordinates,
  # even when the link runs in the opposite direction.
  for (column in coordinates) {
    bound <- bounds[[column]]
    result[[column]] <- vapply(groups, function(i) bound(data[[column]][i]), numeric(1))
  }
  provenance <- grepl("^(\\.source|source_)", original)
  per_record <- original %in% c("alignment_length", "link_id", "identity_pct", "segments", "segments2")
  # A grouped NA must not hide invalid evidence. Only plain scalar columns
  # satisfying the link roles throughout can use the consistent-value path.
  scalar_role <- function(field, value) {
    if (!field %in% c("identity_pct", "alignment_length", ".source_row") ||
        !typeof(value) %in% c("integer", "double") || is.object(value) ||
        length(setdiff(names(attributes(value)), "names")) || any(is.nan(value)))
      return(FALSE)
    # Match the percentage and source-row bounds in data-validation.R.
    switch(field,
      alignment_length = !any(ggchord_alignment_invalid_length(value)),
      identity_pct = all(is.na(value) | (value >= 0 & value <= 100)),
      .source_row = all(is.na(value) |
        (is.finite(value) & value >= 1 & value == floor(value))))
  }
  multi_g <- which(n > 1L)
  for (idx_c in seq_along(original)) {
    column <- original[idx_c]
    x <- data[[column]]
    force_na <- provenance[idx_c] || per_record[idx_c]
    if (is.matrix(x)) {
      # A matrix stores one complete observation per row, not per element.
      if (extra_columns == "list") {
        result[[column]] <- I(lapply(groups, function(i) x[i, , drop = FALSE]))
      } else if (length(multi_g)) {
        res_col <- result[[column]]
        if (force_na) {
          res_col[multi_g, ] <- NA
        } else {
          for (j in multi_g) {
            entries <- groups[[j]]
            first <- unname(x[entries[1L], , drop = FALSE])
            different <- !all(vapply(entries, function(i)
              identical(unname(x[i, , drop = FALSE]), first), logical(1)))
            if (different) res_col[j, ] <- NA
          }
        }
        result[[column]] <- res_col
      }
    } else if (extra_columns == "list" && !scalar_role(column, x)) {
      result[[column]] <- I(lapply(groups, function(i) x[i]))
    } else if (length(multi_g)) {
      res_col <- result[[column]]
      na_val <- ggchord_typed_na(x)
      if (force_na) {
        res_col[multi_g] <- na_val
      } else if (is.atomic(x) && !is.object(x)) {
        # Fast vectorized uniformity check across multi-member groups
        g_rows <- unlist(groups[multi_g], use.names = FALSE)
        g_first <- rep(vapply(groups[multi_g], `[`, integer(1L), 1L), n[multi_g])
        g_idx <- rep(multi_g, n[multi_g])
        xv <- x[g_rows]; xf <- x[g_first]
        diff_mask <- (is.na(xv) != is.na(xf)) | (!is.na(xv) & !is.na(xf) & xv != xf)
        if (any(diff_mask)) res_col[unique(g_idx[diff_mask])] <- na_val
      } else {
        for (j in multi_g) {
          entries <- groups[[j]]
          first_val <- x[entries[1L]]
          different <- !all(vapply(entries, function(i) identical(x[i], first_val), logical(1)))
          if (different) res_col[j] <- na_val
        }
      }
      result[[column]] <- res_col
    }
  }
  if (identity_summary == "weighted_mean") {
    result$summary_pident <- vapply(groups, function(i) {
      stats::weighted.mean(data$identity_pct[i], data$alignment_length[i])
    }, numeric(1))
  }
  if ("record_key" %in% names(data)) {
    result$source_record_keys <- I(lapply(groups, function(i) as.character(data$record_key[i])))
    result$record_key <- NULL
  }
  rownames(result) <- NULL
  # Conversion builds a new data frame. Keep the preceding reader or operation
  # report, not just the column map from this step's temporary conversion.
  prior <- if (any(c("ggchord_import", "ggchord_data_report") %in% names(attributes(input))))
    input else data
  ggchord_attach_data_report(result, "summarize_links",
    inputs = data_report(prior), lineage = data.frame(output_row = seq_len(nrow(result)),
      source_members = result$source_members),
    metadata = list(source_records = data,
      grouped_rows = groups, identity_summary = identity_summary))
}

ggchord_bundle_binned_links <- function(data, grid, min_bundle, input = data) {
  if (!is.numeric(min_bundle) || length(min_bundle) != 1L ||
      !is.finite(min_bundle) || min_bundle < 2 || min_bundle != floor(min_bundle))
    ggchord_stop("link bundle: min_bundle must be an integer of at least two")
  groups <- split(seq_len(nrow(data)), grid$bin_group)
  groups <- unlist(lapply(groups, function(idx) {
    if (length(idx) < min_bundle || grid$direction[idx[1L]] == "unknown") as.list(idx) else list(idx)
  }), recursive = FALSE)
  groups <- groups[order(vapply(groups, min, integer(1)))]
  out <- ggchord_summarize_link_groups(data, groups, grid$weight, input = input)
  combined <- lengths(groups) > 1L
  if (!any(combined)) return(out)
  for (field in intersect(c("qspan", "sspan"), names(data))) {
    value <- data[[field]]
    if (!typeof(value) %in% c("integer", "double") || is.object(value) ||
        length(setdiff(names(attributes(value)), "names"))) next
    # Equal input spans are not the width of the new envelope. Do not
    # replace malformed evidence with apparent missing measurements.
    clear <- combined
    invalid <- ggchord_alignment_invalid_length(value)
    if (any(invalid))
      clear <- clear & !vapply(groups, function(i) any(invalid[i]), logical(1))
    if (any(clear)) out[[field]][clear] <- ggchord_typed_na(value)
  }
  out
}

#' Aggregate interval links in a complete-reference grid
#' @param data Interval links.
#' @param sequences Complete reference dictionary.
#' @param bins Bin count for both axes or named counts for q and s.
#' @param min_bundle Minimum source records in a bundle.
#' @param weight A nonnegative numeric weight column, or NULL for unit weights.
#' @param group_by Optional extra grouping columns.
#' @return A link table with source members and a data report.
#'   If present, plain numeric `qspan` and `sspan` are input spans,
#'   not widths of a new envelope. Combining multiple input rows sets
#'   these columns to typed `NA` for valid spans (positive exact counts
#'   or `NA`), even when equal. Single input rows keep their values.
#'   For original input rows in output group `j`, use
#'   `m <- data_report(result)$metadata` and
#'   `m$source_records[m$grouped_rows[[j]], , drop = FALSE]` before
#'   reordering the result.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' bundled <- bundle_ggchord_links(links, seqs, bins = c(q = 20, s = 20), min_bundle = 2)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = bundled
#'   )
bundle_ggchord_links <- function(data, sequences, bins = 80, min_bundle = 2,
                                 weight = NULL, group_by = NULL) {

  caller <- "bundle_ggchord_links()"
  if (!is.null(weight) && (!is.character(weight) || length(weight) != 1L ||
      !weight %in% names(data))) ggchord_stop(caller, ": weight must name an input column")
  groups <- ggchord_link_group_columns(data, group_by, caller)
  sequences <- as_ggchord_seq(sequences)
  ggchord_require_columns(data, ggchord_ribbon_required_columns(), caller)
  ids <- unique(c(as.character(data$seq_id), as.character(data$seq_id2)))
  domains <- ggchord_domain_types(sequences, caller)[ids]
  if (anyNA(domains)) ggchord_stop(caller, ": unknown source reference")
  links <- as_ggchord_link(data, domain_type = if (length(domains)) domains)
  row_weight <- if (!is.null(weight)) data[[weight]]
  grid <- ggchord_link_bins(links, sequences, bins, row_weight, groups, caller)
  ggchord_mark_table(ggchord_bundle_binned_links(links, grid, min_bundle, input = data), "interval_link")
}

#' Select original link rows
#' @param data A link table.
#' @param seq_ids,keep_pairs Source reference or pair selections.
#' @param min_identity_pct,max_identity_pct,min_length,max_evalue,min_bitscore Numeric filters.
#' @param min_query_coverage,min_subject_coverage Minimum source coverage.
#' @param drop_self_links Whether to remove same-reference links.
#' @param sort_by Column names, optionally prefixing descending columns with "-".
#' @return A link table with a selection report.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' strong <- filter_ggchord_links(links, min_identity_pct = 95, drop_self_links = TRUE)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = strong
#'   )
#' data_report(strong)
filter_ggchord_links <- function(data, seq_ids = NULL, min_identity_pct = NULL,
    max_identity_pct = NULL, min_length = NULL, max_evalue = NULL, min_bitscore = NULL,
    min_query_coverage = NULL, min_subject_coverage = NULL, keep_pairs = NULL,
    drop_self_links = FALSE, sort_by = NULL) {

  result <- ggchord_filter_link_rows(data, seq_ids = seq_ids, min_identity_pct = min_identity_pct,
    max_identity_pct = max_identity_pct, min_length = min_length, max_evalue = max_evalue,
    min_bitscore = min_bitscore, min_query_coverage = min_query_coverage,
    min_subject_coverage = min_subject_coverage, keep_pairs = keep_pairs,
    drop_self_links = drop_self_links, sort_by = sort_by)
  rows <- attr(result$data, "source_rows")
  result$data$source_members <- I(ggchord_link_source_members(data)[rows])
  result$data <- ggchord_mark_table(result$data, "interval_link")
  ggchord_attach_data_report(result$data, "filter_ggchord_links",
    inputs = data_report(data),
    changes = result$report$removed_reasons, metadata = result$report)
}

ggchord_exact_link_representatives <- function(compared, kept, removed) {
  if (!length(removed)) return(integer())
  # Match on base atomic columns first. Rows with the same key can still
  # differ in list or classed columns, so resolve those ties with duplicated().
  columns <- lapply(compared, function(x) {
    if (identical(class(x), "factor") || identical(class(x), c("ordered", "factor")))
      as.integer(x) else x
  })
  ordinary <- Filter(function(x) !is.object(x) && is.null(dim(x)) &&
    typeof(x) %in% c("logical", "integer", "double", "character"), columns)
  codes <- lapply(ordinary, function(x) match(x, x))
  key <- if (length(codes)) do.call(paste, c(unname(codes), sep = ":")) else
    rep.int("", nrow(compared))
  kept_keys <- key[kept]
  representative <- match(key[removed], kept_keys)
  tied <- duplicated(kept_keys) | duplicated(kept_keys, fromLast = TRUE)
  result <- kept[representative]
  if (!any(tied)) return(result)

  candidates <- split(kept[tied], kept_keys[tied])
  for (j in which(tied[representative])) {
    row <- removed[j]
    possible <- candidates[[key[row]]]
    equal <- duplicated(compared[c(possible, row), , drop = FALSE], fromLast = TRUE)
    result[j] <- possible[which(equal)[1L]]
  }
  result
}

#' Select one representative of duplicate links
#' @param data Interval links.
#' @param by Compare exact records, coordinates, or reciprocal overlap.
#' @param tolerance Endpoint tolerance in source units.
#' @param keep Representative selection: first, longest or best_pident.
#' @param min_reciprocal_overlap Minimum overlap fraction for overlap matching.
#' @return A link table with duplicate-to-representative lineage.
#' @export
#' @examples
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' duplicated_input <- rbind(links, links[1, ])
#' unique_links <- deduplicate_ggchord_links(duplicated_input, by="exact")
#' data_report(unique_links)$changes
deduplicate_ggchord_links <- function(data, by = "exact", tolerance = 0,
                                       keep = "first", min_reciprocal_overlap = 0.9) {

  by <- ggchord_match_arg(by, c("exact", "coordinates", "overlap"))
  keep <- ggchord_match_arg(keep, c("first", "longest", "best_pident"))
  links <- as_ggchord_link(data)
  if (by == "exact" && tolerance != 0) ggchord_stop("deduplicate_ggchord_links(): exact requires zero tolerance")
  # The overlap engine reads original direction evidence independently of
  # endpoint order. Run it within each explicit pair and strand group.
  orientation <- ggchord_link_orientation(links)
  grouped <- split(seq_len(nrow(links)), ggchord_link_pair_group(links, orientation))
  selected <- logical(nrow(links))
  duplicates <- list()
  for (rows in grouped) {
    part <- links[rows, , drop = FALSE]
    if (by == "exact") {
      compared <- part[setdiff(names(part), c(".source_row", ".source_line", ".source_file",
        ".source_input", ".source_token", "link_id", "record_key", "source_record_keys",
        "parent_record",
        "source_start", "source_end", "source_start2", "source_end2", "source_members",
        "source_member_locations"))]
      rank <- switch(keep, first = seq_along(rows), longest = order(-part$alignment_length), best_pident = order(-part$identity_pct))
      if (!length(rank)) ggchord_stop("deduplicate_ggchord_links(): representative criterion requires its source column")
      kept <- rank[!duplicated(compared[rank, , drop = FALSE])]
      removed <- setdiff(seq_along(rows), kept)
      representative <- ggchord_exact_link_representatives(compared, kept, removed)
      duplicates[[length(duplicates) + 1L]] <- data.frame(row = rows[removed],
        duplicate_of = rows[representative], reason = rep("exact", length(removed)))
    } else {
      reduced <- ggchord_deduplicate_link_rows(part, tolerance = tolerance, by = by, keep = keep,
        min_reciprocal_overlap = min_reciprocal_overlap)
      kept <- attr(reduced$data, "source_rows")
      removed <- reduced$report$removed
      if (nrow(removed)) {
        duplicates[[length(duplicates) + 1L]] <- data.frame(row = rows[removed$row],
          duplicate_of = rows[removed$duplicate_of], reason = rep(by, nrow(removed)))
      }
    }
    selected[rows[kept]] <- TRUE
  }
  selected <- which(selected)
  result <- links[selected, , drop = FALSE]
  result$source_members <- I(ggchord_link_source_members(links)[selected])
  result <- ggchord_mark_table(result, "interval_link")
  ggchord_attach_data_report(result, "deduplicate_ggchord_links",
    inputs = data_report(data),
    changes = ggchord_rbind_fill(duplicates) %||%
      data.frame(row = integer(), duplicate_of = integer(), reason = character()))
}

#' Summarize adjacent compatible link intervals
#' @param data Interval links.
#' @param max_gap Maximum gap per endpoint, optionally named q and s.
#' @param max_identity_diff_pct Optional maximum source identity difference.
#' @param group_by Additional grouping columns.
#' @param extra_columns Keep consistent values or a list of source values.
#'   Direction columns are structural, not extra columns. If present,
#'   `direction` keeps its input form from the first
#'   row of each group, even when equivalent codes differ.
#'   In either mode, standard numeric `identity_pct`, `alignment_length`
#'   and `.source_row` columns keep their type. A group of one input row
#'   keeps its values; a group of multiple rows gets typed `NA` values in
#'   these columns. This exception to list output applies only to plain
#'   integer or double vectors with valid values or ordinary `NA` throughout.
#'   Invalid input is not repaired by this option.
#'   A requested weighted mean is reported separately in `summary_pident`.
#'   For input records of the original output group `j`, use
#'   `m <- data_report(result)$metadata` and
#'   `m$source_records[m$grouped_rows[[j]], , drop = FALSE]`.
#'   These indices describe the operation, not a later ordering of the rows.
#' @param identity_summary Optionally report a length-weighted source mean.
#' @return A table with envelope spans, source members, and summary indicators.
#'   `n_members` counts the original observations. A previously merged
#'   interval keeps its members and `is_summary` status when merged again.
#'   Where available, `source_member_locations` pairs each member with its
#'   input file, line or other source location.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' summaries <- merge_ggchord_links(links, max_gap = 20, extra_columns = "consistent")
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = summaries
#'   )
#' data_report(summaries)$lineage
merge_ggchord_links <- function(data, max_gap = 0, max_identity_diff_pct = NULL,
    group_by = NULL, extra_columns = "consistent", identity_summary = "none") {

  caller <- "merge_ggchord_links()"
  max_gap <- ggchord_link_axis_pair(max_gap, caller, "max_gap")
  # Promote both gaps before adding them to integer endpoints on either axis.
  storage.mode(max_gap) <- "double"
  identity_summary <- ggchord_match_arg(identity_summary, c("none", "weighted_mean"))
  extra_columns <- ggchord_match_arg(extra_columns, c("consistent", "list"))
  grouping <- ggchord_link_group_columns(data, group_by, caller)
  links <- as_ggchord_link(data)
  if (!is.null(max_identity_diff_pct) && (!is.numeric(max_identity_diff_pct) ||
      length(max_identity_diff_pct) != 1L || !is.finite(max_identity_diff_pct) ||
      max_identity_diff_pct < 0)) ggchord_stop(caller, ": invalid max_identity_diff_pct")
  fields <- c(if (!is.null(max_identity_diff_pct) || identity_summary == "weighted_mean") "identity_pct",
    if (identity_summary == "weighted_mean") "alignment_length")
  ggchord_require_columns(links, fields, caller)
  ggchord_ribbon_numeric_input(links, fields, caller)
  if (identity_summary == "weighted_mean" && any(links$alignment_length <= 0))
    ggchord_stop(caller, ": source alignment lengths must be positive")
  direction <- ggchord_link_orientation(links, caller)
  w_q <- if ("domain_type" %in% names(links)) {
    ifelse(ggchord_is_point_domain(links$domain_type), 0, 1)
  } else rep(1, nrow(links))
  w_s <- if ("domain_type2" %in% names(links)) {
    ifelse(ggchord_is_point_domain(links$domain_type2), 0, 1)
  } else w_q
  groups <- split(seq_len(nrow(links)), ggchord_link_pair_group(links, direction, grouping))
  compatible <- lapply(groups, function(rows) {
    if (length(rows) == 1L || direction[rows[1L]] == "unknown") return(as.list(rows))
    reverse <- direction[rows[1L]] == "opposite"
    qlo <- links$start[rows]
    qhi <- links$end[rows]
    slo <- if (reverse) -links$end2[rows] else links$start2[rows]
    shi <- if (reverse) -links$start2[rows] else links$end2[rows]
    ordered <- order(qlo, slo, qhi, shi)
    last <- ordered[-length(ordered)]
    current <- ordered[-1L]
    wq_cur <- w_q[rows[current]]
    ws_cur <- w_s[rows[current]]
    progresses <- slo[current] >= slo[last] & shi[current] >= shi[last] & qhi[current] >= qhi[last]
    gaps_ok <- qlo[current] <= qhi[last] + max_gap[["q"]] + wq_cur &
      slo[current] <= shi[last] + max_gap[["s"]] + ws_cur
    starts <- c(TRUE, !(progresses & gaps_ok))
    rows <- rows[ordered]
    # Coordinates compare adjacent records. Identity spans the entire active run.
    if (!is.null(max_identity_diff_pct)) {
      identity_pct <- links$identity_pct[rows]
      low <- high <- identity_pct[1L]
      for (i in seq.int(2L, length(rows))) {
        if (!starts[i]) {
          low <- min(low, identity_pct[i])
          high <- max(high, identity_pct[i])
          starts[i] <- high - low > max_identity_diff_pct
        }
        if (starts[i]) low <- high <- identity_pct[i]
      }
    }
    unname(split(rows, cumsum(starts)))
  })
  compatible <- unlist(compatible, recursive = FALSE)
  compatible <- compatible[order(vapply(compatible, min, integer(1)))]
  out <- ggchord_summarize_link_groups(links, compatible, extra_columns = extra_columns,
    identity_summary = identity_summary, input = data)
  wq_out <- if ("domain_type" %in% names(out)) {
    ifelse(ggchord_is_point_domain(out$domain_type), 0, 1)
  } else rep(1, nrow(out))
  ws_out <- if ("domain_type2" %in% names(out)) {
    ifelse(ggchord_is_point_domain(out$domain_type2), 0, 1)
  } else wq_out
  out$qspan <- out$end - out$start + wq_out
  out$sspan <- out$end2 - out$start2 + ws_out
  ggchord_mark_table(out, "interval_link")
}
