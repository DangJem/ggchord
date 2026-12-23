# Keys are allocated when a table is prepared. Sorting and filtering carry
# them as ordinary columns. Source rows never come from the current order.
ggchord_index_records <- function(x, operation) {
  if (!is.data.frame(x)) return(x)
  key <- x[["record_key"]]
  if (is.null(key)) {
    n <- nrow(x)
    scope <- rlang::hash(list(operation, attr(x, "ggchord_import", exact = TRUE),
      lapply(x, identity)))
    x$record_key <- if (n) paste0(scope, "/", seq_len(n)) else character()
  } else if (!is.character(key) || anyNA(key) || any(!nzchar(trimws(key)))) {
    ggchord_stop(operation, ": record_key must contain nonempty identifiers")
  }
  x
}

ggchord_record_evidence <- function(x, operation) {
  fields <- intersect(c("record_key", ".source_input", ".source_row", ".source_line",
    ".source_file", ".source_record", ".source_feature", "seq_id", "seq_id2",
    "feature_id", "match_id", "pair_member", "source_members", "pos", "pos2",
    "start", "end", "start2", "end2", "boundary", "boundary2", "cut_top", "cut_bottom",
    "cut_status", "source_strand", "source_start", "source_end"), names(x))
  evidence <- as.data.frame(lapply(x[fields], identity), optional = TRUE)
  evidence$operation <- rep(operation, nrow(x))
  evidence
}

ggchord_evidence_rows <- function(x) {
  evidence <- attr(x, "ggchord_evidence", exact = TRUE)
  if (is.null(evidence) || is.null(x[["record_key"]])) return(NULL)
  rows <- match(x$record_key, evidence$record_key)
  if (anyNA(rows)) ggchord_stop("data_report(): unrecognized record_key")
  out <- evidence[rows, , drop = FALSE]
  rownames(out) <- NULL
  out
}

ggchord_record_table <- function(x, operation) {
  if (!is.data.frame(x)) return(x)
  x <- ggchord_index_records(x, operation)
  if (anyDuplicated(x$record_key)) {
    x$parent_record <- x$record_key
    x$record_key <- NULL
    x <- ggchord_index_records(x, operation)
  }
  evidence <- ggchord_record_evidence(x, operation)
  if (!is.null(x[["parent_record"]])) evidence$parent_record <- x$parent_record
  attr(x, "ggchord_evidence") <- evidence
  x
}
