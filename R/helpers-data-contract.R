# The first endpoint is unsuffixed; the second uses the same role plus 2.
# q/s remain local algorithm selectors (never accepted as schema prefixes).
ggchord_endpoint_field <- function(side, field) {
  paste0(field, ifelse(side %in% c("s", "second"), "2", ""))
}

ggchord_require_columns <- function(data, columns, caller) {
  if (!is.data.frame(data)) ggchord_stop(caller, ": data must be a data.frame")
  if (anyNA(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data)))
    ggchord_stop(caller, ": column names must be nonempty and unique")
  missing <- setdiff(columns, names(data))
  if (length(missing)) ggchord_stop(caller, ": missing required column(s): ", paste(missing, collapse = ", "))
  invisible(data)
}

# Enumerate inclusive interval intersections with sorted input starts. Each
# pair contains the later start, so the two passes include ties only once.
# Work and intermediate storage depend on actual hits, even when a very long
# interval spans many short, otherwise disjoint observations and windows.
ggchord_interval_overlap_pairs <- function(left, right, lower, upper) {
  win <- order(lower)
  window_starts <- lower[win]
  before <- findInterval(lower, left, left.open = TRUE)
  n_intervals <- findInterval(upper, left) - before
  through <- findInterval(left, window_starts)
  n_windows <- findInterval(right, window_starts) - through
  consecutive <- function(offset, count) rep(offset, count) + sequence(count)
  list(input = c(consecutive(before, n_intervals), rep(seq_along(left), n_windows)),
    window = c(rep(seq_along(lower), n_intervals), win[consecutive(through, n_windows)]))
}
# Structural roles are evaluated against the original observation table.
ggchord_structural_fields <- unique(c("length", "row_id", "row_id2", "column", "column2",
  "source_pos", "cut_top", "cut_bottom", "domain_type", "domain_type2", "topology",
  "direction",
  unlist(lapply(c("q", "s"), ggchord_endpoint_field,
    field = c("seq_id", "start", "end", "pos", "strand")), use.names = FALSE)))

ggchord_source_roles <- union(ggchord_structural_fields,
  c("letter", "alphabet", "sequence", "alignment_id", "instance_id", "instance_id2", "ring_id", "ring_id2",
    "boundary", "boundary2", "feature_id", "site_id", "entity_id", "pair_member", "label"))

# Combine tables with different columns, supplying typed missing values.
ggchord_rbind_fill <- function(xs, mixed_factor_fields = character()) {
  xs <- Filter(function(x) !is.null(x), xs)
  n_xs <- length(xs)
  if (n_xs == 0L) return(NULL)
  if (n_xs == 1L) return(xs[[1L]])
  fields <- lapply(xs, names)
  seen <- unlist(fields, use.names = FALSE)
  cols <- unique(seen)
  # Fast columnar path for plain data.frames with default integer row names
  # and atomic/list (non-S3, non-matrix) columns — avoids base::rbind.data.frame's
  # quadratic row-name and per-row overhead.
  if (is.null(names(xs)) || !any(nzchar(names(xs)))) {
    nrows <- vapply(xs, nrow, integer(1L))
    all_plain <- all(vapply(xs, function(d) {
      identical(class(d), "data.frame") && length(attributes(d)) == 3L &&
        .row_names_info(d, 1L) <= 0L
    }, logical(1L)))
    if (all_plain) {
      total_n <- sum(nrows)
      out_cols <- vector("list", length(cols))
      names(out_cols) <- cols
      fast_ok <- TRUE
      for (ci in seq_along(cols)) {
        col_name <- cols[ci]
        col_list <- vector("list", n_xs)
        template <- NULL
        has_factor <- FALSE
        has_non_plain_obj <- FALSE
        has_list <- FALSE
        has_mat <- FALSE
        for (i in seq_len(n_xs)) {
          v <- .subset2(xs[[i]], col_name)
          if (!is.null(v)) {
            if (is.null(template)) template <- v
            if (is.factor(v)) has_factor <- TRUE
            else if (is.matrix(v) || !is.null(dim(v))) has_mat <- TRUE
            else if (is.list(v)) has_list <- TRUE
            else if (is.object(v)) has_non_plain_obj <- TRUE
            col_list[[i]] <- v
          }
        }
        if (has_factor || has_mat || has_non_plain_obj) {
          fast_ok <- FALSE
          break
        }
        if (has_list) {
          # Only take fast path if all present entries are lists (including I(list()))
          all_lists <- all(vapply(col_list, function(v) is.null(v) || is.list(v), logical(1L)))
          if (!all_lists) { fast_ok <- FALSE; break }
          is_asis <- inherits(template, "AsIs")
          for (i in seq_len(n_xs)) {
            if (is.null(col_list[[i]])) col_list[[i]] <- vector("list", nrows[i])
            else if (inherits(col_list[[i]], "AsIs")) class(col_list[[i]]) <- setdiff(class(col_list[[i]]), "AsIs")
          }
          combined <- unlist(col_list, recursive = FALSE, use.names = FALSE)
          if (is_asis) combined <- I(combined)
          out_cols[[ci]] <- combined
        } else {
          for (i in seq_len(n_xs)) {
            if (is.null(col_list[[i]])) {
              col_list[[i]] <- rep(template[NA_integer_], length.out = nrows[i])
            }
          }
          out_cols[[ci]] <- unlist(col_list, recursive = FALSE, use.names = FALSE)
        }
      }
      if (fast_ok) {
        return(structure(out_cols, row.names = .set_row_names(total_n), class = "data.frame"))
      }
    }
  }
  first_table <- rep(seq_along(xs), lengths(fields))[match(cols, seen)]
  sources <- xs
  xs <- Map(function(d, present) {
    plain <- identical(class(d), "data.frame") && length(attributes(d)) == 3L &&
      !anyNA(present) && all(nzchar(present)) && !anyDuplicated(present)
    if (plain && identical(present, cols)) return(d)
    miss <- setdiff(cols, present)
    fill <- lapply(miss, function(m) {
      column <- sources[[first_table[match(m, cols)]]][[m]]
      rep(column[NA_integer_], length.out = nrow(d))
    })
    names(fill) <- miss
    if (plain) {
      columns <- as.list(d)
      columns[miss] <- fill
      return(structure(columns[cols], row.names = .row_names_info(d, 0L), class = "data.frame"))
    }
    for (m in miss) d[[m]] <- fill[[m]]
    d[, cols, drop = FALSE]
  }, xs, fields)
  for (field in intersect(mixed_factor_fields, cols)) {
    values <- lapply(xs, `[[`, field)
    if (any(vapply(values, is.factor, logical(1))) && any(vapply(values, is.numeric, logical(1)))) {
      for (i in seq_along(xs)) xs[[i]][[field]] <- as.character(values[[i]])
    }
  }
  if (!is.null(names(xs))) {
    controls <- names(formals(base::rbind.data.frame))
    names(xs)[names(xs) %in% controls] <- ""
  }
  do.call(rbind, xs)
}
