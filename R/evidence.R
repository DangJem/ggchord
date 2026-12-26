# Keys are allocated when a table is prepared. Sorting and filtering carry
# them as ordinary columns. Source rows never come from the current order.
ggchord_index_records <- function(x, operation) {
  if (!is.data.frame(x)) return(x)
  key <- x[["record_key"]]
  if (is.null(key)) {
    n <- nrow(x)
    scope <- rlang::hash(list(operation, attr(x, "ggchord_import", exact = TRUE),
      lapply(x[setdiff(names(x), ".source_file")], identity)))
    x$record_key <- if (n) paste0(scope, "/", seq_len(n)) else character()
  } else if (!is.character(key) || anyNA(key) || any(!nzchar(trimws(key)))) {
    ggchord_stop(operation, ": record_key must contain nonempty identifiers")
  }
  x
}

ggchord_record_evidence <- function(x, operation) {
  fields <- intersect(c("record_key", ".source_input", ".source_row", ".source_line",
    ".source_file", ".source_token", ".source_record", ".source_feature",
    "source_input", "source_block", "source_segment", "source_component", ".source_match",
    ".source_fragment", "seq_id", "seq_id2",
    "feature_id", "match_id", "pair_member", "source_members", "source_record_keys", "pos", "pos2",
    "start", "end", "start2", "end2", "boundary", "boundary2", "cut_top", "cut_bottom",
    "cut_status", "source_strand", "source_start", "source_end",
    "input_index", "transform", "derived", "source_location"), names(x))
  evidence <- as.data.frame(lapply(x[fields], identity), optional = TRUE)
  evidence$operation <- rep(operation, nrow(x))
  evidence
}

ggchord_evidence_rows <- function(x, strict = TRUE) {
  evidence <- attr(x, "ggchord_evidence", exact = TRUE)
  if (is.null(evidence) || is.null(x[["record_key"]])) return(NULL)
  keys <- x$record_key
  rows <- match(keys, evidence$record_key)
  bad <- is.na(rows) & !is.na(keys)
  if (any(bad) && strict) ggchord_stop("data_report(): unrecognized record_key")
  if (all(is.na(rows)) && !anyNA(keys)) return(NULL)
  out <- evidence[rows, , drop = FALSE]
  rownames(out) <- NULL
  out
}

ggchord_derive_record_keys <- function(x, operation) {
  n <- nrow(x)
  if (!n) return(character())
  sig_fields <- intersect(c("parent_record", "seq_id", "seq_id2", "start", "end",
    "start2", "end2", "pos", "pos2", "column", "locus_id", "local_position",
    "alignment_row"), names(x))
  keys <- vapply(seq_len(n), function(i) {
    vals <- lapply(sig_fields, function(f) x[[f]][[i]])
    names(vals) <- sig_fields
    rlang::hash(list(op = operation, fields = vals))
  }, character(1))
  if (anyDuplicated(keys)) {
    # Disambiguate truly identical rows deterministically within the output.
    keys <- make.unique(keys, sep = "#")
  }
  keys
}

ggchord_record_table <- function(x, operation, source_evidence = NULL, always_derive = FALSE) {
  if (!is.data.frame(x)) return(x)
  x <- ggchord_index_records(x, operation)
  if (!is.null(source_evidence) && is.data.frame(source_evidence) &&
      "record_key" %in% names(source_evidence) && !is.null(x[["record_key"]])) {
    rows <- match(x$record_key, source_evidence$record_key)
    previous <- source_evidence[rows, , drop = FALSE]
    rownames(previous) <- NULL
  } else {
    previous <- ggchord_evidence_rows(x, strict = FALSE)
  }
  if (isTRUE(always_derive) || anyDuplicated(x$record_key)) {
    x$parent_record <- x$record_key
    x$record_key <- ggchord_derive_record_keys(x, operation)
  }
  evidence <- ggchord_record_evidence(x, operation)
  if (!is.null(previous)) {
    # Only compare against immutable canonical columns; never recurse over
    # derived_* or operation metadata emitted by prior conversions, and never
    # let an unmatched NA row overwrite valid source facts.
    meta_cols <- c("record_key", "operation", "previous_operation", "parent_record")
    original <- setdiff(names(previous)[!startsWith(names(previous), "derived_")], meta_cols)
    matched <- if ("record_key" %in% names(previous)) !is.na(previous$record_key) else rep(TRUE, nrow(previous))
    for (field in original) {
      if (!field %in% names(evidence)) {
        evidence[[field]] <- previous[[field]]
      } else if (!identical(previous[[field]], evidence[[field]])) {
        prev_val <- previous[[field]]
        cur_val <- evidence[[field]]
        diff <- matched & vapply(seq_len(length(cur_val)), function(k) {
          !identical(unname(prev_val[k]), unname(cur_val[k]))
        }, logical(1))
        merged <- prev_val
        if (any(!matched)) merged[!matched] <- cur_val[!matched]
        if (any(diff)) {
          dname <- paste0("derived_", field)
          dcol <- cur_val
          dcol[!diff] <- dcol[NA_integer_]
          evidence[[dname]] <- dcol
        }
        evidence[[field]] <- merged
      }
    }
    prev_op <- previous$operation
    if (any(matched)) evidence$previous_operation <- prev_op
  }
  if (!is.null(x[["parent_record"]])) evidence$parent_record <- x$parent_record
  attr(x, "ggchord_evidence") <- evidence
  x
}
