# ribbon-utils.R - ribbon filtering, deduplication and merging
#
# v0.8.0: ggchord_filter_link_rows(), ggchord_deduplicate_link_rows() and
# merge_ggchord_ribbons() prepare alignment tables before plotting. All three
# keep the original column order plus extra columns, return a report, and
# attach the original row numbers as the "source_rows" attribute of the data.

ggchord_ribbon_numeric_input <- function(data, columns, caller) {
  for (column in columns) {
    if (!is.numeric(data[[column]]) || any(!is.finite(data[[column]])))
      ggchord_stop(caller, ": ", column, " must contain finite numeric values")
  }
  for (column in intersect(c("seq_id", "seq_id2"), names(data)))
    ggchord_conversion_ids(data[[column]], caller)
  invisible(NULL)
}

# Without a separate reference dictionary, use the coordinate declarations
# on the relationship table, following as_ggchord_link() for an omitted
# second-end declaration.
ggchord_link_widths <- function(data, caller) {
  query <- data[["domain_type"]] %||% rep("cell", nrow(data))
  subject <- data[["domain_type2"]] %||% query
  ggchord_check_declared_domain(query, NULL, caller)
  ggchord_check_declared_domain(subject, NULL, caller, "domain_type2")
  list(q = ifelse(ggchord_is_point_domain(query), 0, 1),
    s = ifelse(ggchord_is_point_domain(subject), 0, 1))
}

ggchord_link_coverage_rejections <- function(start, end, reference, minimum, width = 1) {
  unavailable <- is.na(reference) | reference <= 0
  if (all(unavailable)) return(which(unavailable))
  span <- abs(as.double(end) - as.double(start)) + width
  pct <- ifelse(unavailable, NA_real_, span / reference * 100)
  below <- is.na(pct) | pct < minimum
  if (minimum <= 0 || minimum > 100) return(which(below))

  # Use decimal percentages with up to six places only if they round-trip
  # exactly. Never round an adjacent threshold onto the grid.
  scale <- 1e6
  k <- round(minimum * scale)
  if (k / scale != minimum) return(which(below))
  rows <- which(width == 1 & !unavailable & reference < 2^53 & reference == floor(reference) &
    is.finite(span) & span >= 1 & span < 2^53 & span == floor(span))

  # Compare discrete spans to ceil(d*k/base) without forming the large product.
  # Use ceil(r*k/base) = r - floor(r*(base-k)/base) above 50%. This keeps
  # the tail product below 5e15 and q*k <= d. Both are exact integers and
  # half an ULP of each quotient is less than the smallest step (1/base).
  base <- 100 * scale
  d <- reference[rows]
  q <- floor(d / base)
  r <- d - base * q
  tail <- r * min(k, base - k) / base
  units <- if (k <= base / 2) ceiling(tail) else r - floor(tail)
  below[rows] <- span[rows] < q * k + units
  which(below)
}

ggchord_filter_link_rows <- function(
    ribbon_data,
    seq_ids = NULL,
    min_identity_pct = NULL,
    max_identity_pct = NULL,
    min_length = NULL,
    max_evalue = NULL,
    min_bitscore = NULL,
    min_query_coverage = NULL,
    min_subject_coverage = NULL,
    keep_pairs = NULL,
    drop_self_links = TRUE,
    sort_by = NULL) {
  if (!is.data.frame(ribbon_data)) {
    ggchord_stop("filter_ggchord_links(): ribbon_data must be a data.frame",
         call. = FALSE)
  }
  req <- c("seq_id", "seq_id2")
  missing <- setdiff(req, colnames(ribbon_data))
  if (length(missing) > 0) {
    ggchord_stop("filter_ggchord_links(): ribbon_data is missing required column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  thresholds <- list(min_identity_pct = min_identity_pct, max_identity_pct = max_identity_pct,
    min_length = min_length, max_evalue = max_evalue, min_bitscore = min_bitscore,
    min_query_coverage = min_query_coverage, min_subject_coverage = min_subject_coverage)
  for (name in names(thresholds)) {
    value <- thresholds[[name]]
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1L || !is.finite(value)))
      ggchord_stop("filter_ggchord_links(): ", name, " must be NULL or one finite number")
  }
  if (!is.logical(drop_self_links) || length(drop_self_links) != 1L || is.na(drop_self_links))
    ggchord_stop("filter_ggchord_links(): drop_self_links must be TRUE or FALSE")
  n_input <- nrow(ribbon_data)
  rej_rows_list <- list()
  rej_reasons_list <- list()
  kept <- rep(TRUE, n_input)
  mark_reason <- function(idx, value) {
    if (length(idx) > 0L) {
      kept[idx] <<- FALSE
      k <- length(rej_rows_list) + 1L
      rej_rows_list[[k]] <<- idx
      rej_reasons_list[[k]] <<- rep.int(value, length(idx))
    }
  }

  require_col <- function(col, arg) {
    if (!col %in% colnames(ribbon_data)) {
      ggchord_stop(sprintf(paste0(
        "filter_ggchord_links(): column '%s' is required for the '%s' ",
        "filter but is missing from ribbon_data"), col, arg), call. = FALSE)
    }
    if (!is.numeric(ribbon_data[[col]])) ggchord_stop(
      "filter_ggchord_links(): ", col, " must be numeric for ", arg)
  }

  if (!is.null(seq_ids)) {
    idx <- which(!(ribbon_data$seq_id %in% seq_ids &
                     ribbon_data$seq_id2 %in% seq_ids))
    if (length(idx) > 0) mark_reason(idx, "seq_ids")
  }
  if (!is.null(min_identity_pct)) {
    require_col("identity_pct", "min_identity_pct")
    idx <- which(is.na(ribbon_data$identity_pct) | ribbon_data$identity_pct < min_identity_pct)
    if (length(idx) > 0) mark_reason(idx, "min_identity_pct")
  }
  if (!is.null(max_identity_pct)) {
    require_col("identity_pct", "max_identity_pct")
    idx <- which(is.na(ribbon_data$identity_pct) | ribbon_data$identity_pct > max_identity_pct)
    if (length(idx) > 0) mark_reason(idx, "max_identity_pct")
  }
  if (!is.null(min_length)) {
    require_col("alignment_length", "min_length")
    idx <- which(is.na(ribbon_data$alignment_length) | ribbon_data$alignment_length < min_length)
    if (length(idx) > 0) mark_reason(idx, "min_length")
  }
  if (!is.null(max_evalue)) {
    require_col("evalue", "max_evalue")
    idx <- which(is.na(ribbon_data$evalue) | ribbon_data$evalue > max_evalue)
    if (length(idx) > 0) mark_reason(idx, "max_evalue")
  }
  if (!is.null(min_bitscore)) {
    require_col("bitscore", "min_bitscore")
    idx <- which(is.na(ribbon_data$bitscore) | ribbon_data$bitscore < min_bitscore)
    if (length(idx) > 0) mark_reason(idx, "min_bitscore")
  }
  if (!is.null(min_query_coverage)) {
    if ("qcovs" %in% colnames(ribbon_data)) {
      require_col("qcovs", "min_query_coverage")
      cov <- ribbon_data$qcovs
      idx <- which(is.na(cov) | cov < min_query_coverage)
    } else {
      require_col("ref_length", "min_query_coverage")
      require_col("start", "min_query_coverage")
      require_col("end", "min_query_coverage")
      widths <- ggchord_link_widths(ribbon_data, "filter_ggchord_links()")
      idx <- ggchord_link_coverage_rejections(ribbon_data$start, ribbon_data$end,
        ribbon_data$ref_length, min_query_coverage, widths$q)
    }
    if (length(idx) > 0) mark_reason(idx, "min_query_coverage")
  }
  if (!is.null(min_subject_coverage)) {
    require_col("ref_length2", "min_subject_coverage")
    require_col("start2", "min_subject_coverage")
    require_col("end2", "min_subject_coverage")
    widths <- ggchord_link_widths(ribbon_data, "filter_ggchord_links()")
    idx <- ggchord_link_coverage_rejections(ribbon_data$start2, ribbon_data$end2,
      ribbon_data$ref_length2, min_subject_coverage, widths$s)
    if (length(idx) > 0) mark_reason(idx, "min_subject_coverage")
  }
  if (isTRUE(drop_self_links)) {
    q <- ribbon_data$seq_id
    s <- ribbon_data$seq_id2
    # Endpoint factors can use independent level sets. Compare labels only.
    if (is.factor(q) && is.factor(s)) {
      q <- as.character(q)
      s <- as.character(s)
    }
    idx <- which(q == s)
    if (length(idx) > 0) mark_reason(idx, "self_link")
  }
  if (!is.null(keep_pairs)) {
    pairs <- normalize_keep_pairs(keep_pairs)
    ggchord_conversion_ids(pairs$q, "ggchord_filter_link_rows() keep_pairs")
    ggchord_conversion_ids(pairs$s, "ggchord_filter_link_rows() keep_pairs")
    allowed_keys <- unique(c(paste(pairs$q, pairs$s, sep = "\r"),
                             paste(pairs$s, pairs$q, sep = "\r")))
    row_keys <- paste(as.character(ribbon_data$seq_id),
                      as.character(ribbon_data$seq_id2), sep = "\r")
    idx <- which(!row_keys %in% allowed_keys)
    if (length(idx) > 0) mark_reason(idx, "keep_pairs")
  }

  removed_rows <- which(!kept)
  out <- ribbon_data[kept, , drop = FALSE]
  kept_src <- which(kept)

  sort_info <- NULL
  if (!is.null(sort_by)) {
    if (!is.character(sort_by) || length(sort_by) == 0 || anyNA(sort_by) || any(!nzchar(sort_by))) {
      ggchord_stop("filter_ggchord_links(): sort_by must be a non-empty character vector",
           call. = FALSE)
    }
    keys <- lapply(sort_by, function(nm) {
      desc <- FALSE
      col <- nm
      if (grepl("^-", nm)) {
        desc <- TRUE
        col <- sub("^-", "", nm)
      } else if (grepl("^desc:", nm)) {
        desc <- TRUE
        col <- sub("^desc:", "", nm)
      }
      if (!col %in% colnames(out)) {
        ggchord_stop("filter_ggchord_links(): sort_by column not found: ", col,
             call. = FALSE)
      }
      list(col = col, desc = desc)
    })
    ord_args <- lapply(keys, function(k) {
      v <- out[[k$col]]
      if (nrow(out) > 1L && typeof(v) == "list" && !isS4(v) &&
          all(class(v) %in% c("list", "AsIs")) && is.null(dim(v))) {
        ggchord_stop("filter_ggchord_links(): sort_by column '", k$col,
          "' is a list; supply one sortable value per row",
          " (for merged links, consider extra_columns = 'consistent')")
      }
      if (is.character(v)) v <- factor(v, levels = unique(v))
      key <- if (k$desc) -xtfrm(v) else xtfrm(v)
      size <- length(key)
      if (size != nrow(out)) {
        ggchord_stop("filter_ggchord_links(): sort_by column '", k$col,
          "' must produce one ordering value per retained row; got ",
          size, ", expected ", nrow(out))
      }
      key
    })
    ord <- do.call(order, unname(ord_args))
    out <- out[ord, , drop = FALSE]
    kept_src <- kept_src[ord]
    sort_info <- sort_by
  }

  attr(out, "source_rows") <- kept_src

  removed_detail <- if (length(rej_rows_list) == 0L) {
    data.frame(row = integer(0), reason = character(0))
  } else {
    rr <- unlist(rej_rows_list, use.names = FALSE)
    rs <- unlist(rej_reasons_list, use.names = FALSE)
    ord_r <- order(rr)
    list2DF(list(row = rr[ord_r], reason = rs[ord_r]))
  }
  if (nrow(removed_detail) == 0) {
    removed_by_reason <- data.frame(reason = character(0), n = integer(0))
  } else {
    removed_by_reason <- as.data.frame(table(removed_detail$reason),
                                       stringsAsFactors = FALSE)
    names(removed_by_reason) <- c("reason", "n")
  }

  list(
    data = out,
    report = list(
      n_input = n_input,
      n_kept = sum(kept),
      n_removed = sum(!kept),
      removed_by_reason = removed_by_reason,
      removed_rows = removed_rows,
      removed_reasons = removed_detail,
      kept_rows = which(kept),
      sort_by = sort_info
    )
  )
}

normalize_keep_pairs <- function(pairs) {
  if (is.data.frame(pairs)) {
    if (ncol(pairs) < 2) {
      ggchord_stop("keep_pairs data.frame must have at least two columns (query, subject)",
           call. = FALSE)
    }
    return(data.frame(
      q = as.character(pairs[[1]]),
      s = as.character(pairs[[2]]),
      stringsAsFactors = FALSE
    ))
  }
  if (is.matrix(pairs)) {
    if (ncol(pairs) < 2) {
      ggchord_stop("keep_pairs matrix must have at least two columns (query, subject)",
           call. = FALSE)
    }
    return(data.frame(
      q = as.character(pairs[, 1]),
      s = as.character(pairs[, 2]),
      stringsAsFactors = FALSE
    ))
  }
  if (is.list(pairs)) {
    if (length(pairs) == 2 && all(vapply(pairs, function(x) {
      is.character(x) && length(x) == 1
    }, logical(1)))) {
      return(data.frame(q = pairs[[1]], s = pairs[[2]],
                        stringsAsFactors = FALSE))
    }
    ok <- all(vapply(pairs, function(x) {
      is.character(x) && length(x) == 2
    }, logical(1)))
    if (!ok) {
      ggchord_stop("keep_pairs must be a data.frame/matrix with query/subject columns, a list of length-2 character vectors, or a single length-2 character vector",
           call. = FALSE)
    }
    m <- do.call(rbind, pairs)
    return(data.frame(q = m[, 1], s = m[, 2], stringsAsFactors = FALSE))
  }
  if (is.character(pairs) && length(pairs) == 2) {
    return(data.frame(q = pairs[1], s = pairs[2], stringsAsFactors = FALSE))
  }
  ggchord_stop("keep_pairs must be a data.frame/matrix with query/subject columns, a list of length-2 character vectors, or a single length-2 character vector",
       call. = FALSE)
}

ggchord_deduplicate_link_rows <- function(
    ribbon_data,
    tolerance = 0,
    by = c("exact", "coordinates", "overlap"),
    keep = c("best_pident", "longest", "first"),
    min_reciprocal_overlap = 0.9) {
  by <- ggchord_match_arg(by)
  keep <- ggchord_match_arg(keep)
  if (!is.data.frame(ribbon_data)) {
    ggchord_stop("deduplicate_ggchord_links(): ribbon_data must be a data.frame",
         call. = FALSE)
  }
  req <- c(ggchord_ribbon_required_columns(),
    switch(keep, first = character(), longest = "alignment_length", best_pident = "identity_pct"))
  missing <- setdiff(req, colnames(ribbon_data))
  if (length(missing) > 0) {
    ggchord_stop("deduplicate_ggchord_links(): ribbon_data is missing required column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  ggchord_ribbon_numeric_input(ribbon_data, setdiff(req, c("seq_id", "seq_id2")),
    "ggchord_deduplicate_link_rows()")
  if (!is.numeric(tolerance) || length(tolerance) != 1 || is.na(tolerance) ||
      !is.finite(tolerance) || tolerance < 0) {
    ggchord_stop("deduplicate_ggchord_links(): tolerance must be a non-negative number",
         call. = FALSE)
  }
  if (!is.numeric(min_reciprocal_overlap) || length(min_reciprocal_overlap) != 1 ||
      is.na(min_reciprocal_overlap) || min_reciprocal_overlap < 0 ||
      min_reciprocal_overlap > 1) {
    ggchord_stop("deduplicate_ggchord_links(): min_reciprocal_overlap must be in [0, 1]",
         call. = FALSE)
  }

  n <- nrow(ribbon_data)
  if (n == 0) {
    out <- ribbon_data
    attr(out, "source_rows") <- integer(0)
    return(list(
      data = out,
      report = list(
        n_input = 0L, n_kept = 0L, n_removed = 0L,
        removed = data.frame(row = integer(0), duplicate_of = integer(0),
                             reason = character(0))
      )
    ))
  }

  widths <- ggchord_link_widths(ribbon_data, "deduplicate_ggchord_links()")
  pair <- paste(ribbon_data$seq_id, ribbon_data$seq_id2, widths$q, widths$s, sep = "\r")
  grp <- split(seq_len(n), pair)
  relative_direction <- ggchord_link_orientation(ribbon_data)
  keep_idx <- logical(n)
  removed_rows <- integer(n)
  representatives <- integer(n)
  n_removed <- 0L
  indexed <- (by != "overlap" || min_reciprocal_overlap > 0) &&
    all(vapply(ribbon_data[c("start", "end", "start2", "end2")], function(x)
      !is.object(x) && is.null(dim(x)), logical(1)))
  if (indexed && by == "overlap") {
    qs_d <- as.double(ribbon_data$start)
    qe_d <- as.double(ribbon_data$end)
    ss_d <- as.double(ribbon_data$start2)
    se_d <- as.double(ribbon_data$end2)
    dir_int <- match(relative_direction, unique(relative_direction))
  }

  is_dup <- function(a, b) {
    if (relative_direction[a] != relative_direction[b]) return(FALSE)
    if (by == "exact") {
      return(identical(
        unname(unlist(ribbon_data[a, c("start", "end", "start2", "end2")])),
        unname(unlist(ribbon_data[b, c("start", "end", "start2", "end2")]))))
    }
    if (by == "coordinates") {
      d <- max(abs(ribbon_data$start[a] - ribbon_data$start[b]),
               abs(ribbon_data$end[a] - ribbon_data$end[b]),
               abs(ribbon_data$start2[a] - ribbon_data$start2[b]),
               abs(ribbon_data$end2[a] - ribbon_data$end2[b]))
      return(d <= tolerance)
    }
    qr <- interval_recip_overlap(ribbon_data$start[a], ribbon_data$end[a],
                                 ribbon_data$start[b], ribbon_data$end[b], widths$q[a])
    sr <- interval_recip_overlap(ribbon_data$start2[a], ribbon_data$end2[a],
                                 ribbon_data$start2[b], ribbon_data$end2[b], widths$s[a])
    is.finite(qr) && is.finite(sr) &&
      qr >= min_reciprocal_overlap && sr >= min_reciprocal_overlap
  }
  for (g in grp) {
    if (length(g) <= 1) {
      keep_idx[g] <- TRUE
      next
    }
    # Visit the best candidate first. A better late replacement can otherwise
    # duplicate another survivor, or inherit rows it does not itself match.
    # Rank ties retain the existing coordinate order, then input order.
    ord_g <- if (keep == "first") {
      g
    } else {
      score <- if (keep == "longest") ribbon_data$alignment_length else ribbon_data$identity_pct
      g[order(-score[g], ribbon_data$start[g], ribbon_data$start2[g])]
    }
    # For coordinate matching, index possible starts on both axes and look
    # in the smaller range while retaining representative rank order.
    index_axis <- function(start) {
      reach <- if (by == "exact") 0 else tolerance
      lower <- start - reach
      upper <- start + reach
      margin <- 8 * .Machine$double.eps * pmax(1, abs(lower), abs(upper), abs(start))
      lower <- ifelse(is.finite(lower), lower - margin, -Inf)
      upper <- ifelse(is.finite(upper), upper + margin, Inf)
      order <- order(start)
      first <- findInterval(lower, start[order], left.open = TRUE) + 1L
      last <- findInterval(upper, start[order])
      list(order = order, first = first, last = last, count = pmax(0L, last - first + 1L))
    }
    if (indexed && by == "overlap" && length(ord_g) >= 2L) {
      by_code <- 3L
      res_c <- .Call(c_dedup_links_group,
        qs_d, qe_d, ss_d, se_d,
        dir_int,
        as.integer(ord_g), by_code, as.double(tolerance), as.double(min_reciprocal_overlap),
        as.double(widths$q[ord_g[1L]]), as.double(widths$s[ord_g[1L]]))
      k_c <- res_c[[1L]]; r_c <- res_c[[2L]]
      keep_idx[ord_g[k_c]] <- TRUE
      dup_at <- which(!k_c)
      if (length(dup_at)) {
        nd <- length(dup_at)
        idx_rng <- seq.int(n_removed + 1L, n_removed + nd)
        removed_rows[idx_rng] <- ord_g[dup_at]
        representatives[idx_rng] <- r_c[dup_at]
        n_removed <- n_removed + nd
      }
      next
    }
    if (indexed) {
      q <- index_axis(as.double(ribbon_data$start[ord_g]))
      s <- index_axis(as.double(ribbon_data$start2[ord_g]))
    }
    for (i in seq_along(ord_g)) {
      cur <- ord_g[i]
      if (keep_idx[cur]) next
      dup_of <- NA_integer_
      candidates <- if (indexed) {
        axis <- if (q$count[i] <= s$count[i]) q else s
        if (axis$count[i]) {
          rows <- axis$order[seq.int(axis$first[i], axis$last[i])]
          sort(rows[rows < i & keep_idx[ord_g[rows]]])
        } else integer()
      } else seq_len(i - 1L)
      for (j in candidates) {
        prev <- ord_g[j]
        if (!keep_idx[prev]) next
        if (is_dup(prev, cur)) {
          dup_of <- prev
          break
        }
      }
      if (is.na(dup_of)) {
        keep_idx[cur] <- TRUE
      } else {
        n_removed <- n_removed + 1L
        removed_rows[n_removed] <- cur
        representatives[n_removed] <- dup_of
      }
    }
  }

  out <- ribbon_data[keep_idx, , drop = FALSE]
  attr(out, "source_rows") <- which(keep_idx)
  removed <- data.frame(row = removed_rows[seq_len(n_removed)],
    duplicate_of = representatives[seq_len(n_removed)],
    reason = rep(paste0("duplicate_", by), n_removed), stringsAsFactors = FALSE)
  list(
    data = out,
    report = list(
      n_input = n,
      n_kept = sum(keep_idx),
      n_removed = sum(!keep_idx),
      removed = removed
    )
  )
}
