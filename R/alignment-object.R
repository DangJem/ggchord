#' Extract displayed alignment cells and their source positions
#'
#' @param alignment A compact alignment returned by [as_ggchord_alignment()]
#'   or [read_aligned_fasta()]. Subset it first to expand only the desired cells.
#' @return One row per selected sequence and alignment column, with the original
#'   `row_id`, `column`, `letter`, `pos`, gap flags, alphabet and source metadata.
#'   Gaps return a missing source position. Source verification records a
#'   comparison with the supplied reference string when available.
#' @export
#' @examples
#' alignment <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), "DNA")
#' alignment[, 2:4]
#' alignment_cells(alignment["A", 2:4])
alignment_cells <- function(alignment) {
  if (!inherits(alignment, "ggchord_alignment"))
    ggchord_stop("alignment_cells(): supply an object returned by as_ggchord_alignment()")
  x <- alignment
  cols <- x$columns
  ids <- names(x$strings)
  row <- rep(x$rows, each = length(cols))
  letter <- character(length(row))
  pos <- rep(NA_real_, length(row))
  for (k in seq_along(x$rows)) {
    if (!length(cols)) break
    i <- x$rows[k]
    at <- seq_along(cols) + (k - 1L) * length(cols)
    letter[at] <- substring(x$strings[i], cols, cols)
    present <- !cols %in% x$gaps[[i]]
    offset <- cols[present] - findInterval(cols[present], x$gaps[[i]]) - 1
    pos[at[present]] <- ggchord_alignment_pos(offset, x$source$start[i],
      x$source$strand[i] == "-", x$circular, x$source$source_length[i])
  }
  n <- length(row)
  out <- data.frame(alignment_id = rep(x$alignment_id, n), row_id = ids[row], column = rep(cols, length(x$rows)), letter = letter, pos = pos,
    seq_id = as.character(x$source$seq_id[row]), is_gap = is.na(pos),
    strand = as.character(x$source$strand[row]), alphabet = rep(x$alphabet, n),
    seq_unit = rep(if (x$alphabet == "AA") "aa" else "bp", n),
    source_verified = rep("sequence" %in% names(x$source), n), .source_row = row,
    source_scope = rep(x$scope, n), stringsAsFactors = FALSE)
  if (x$circular) out$source_circular <- rep(TRUE, nrow(out))
  for (key in intersect(c("source_length", ".source_line", ".source_file"), names(x$source)))
    out[[key]] <- x$source[[key]][out$.source_row]
  attr(out, "ggchord_conversion") <- attr(x, "ggchord_conversion")
  provenance <- attr(x, "ggchord_import")
  if (!is.null(provenance)) {
    # The imported alignment counts records; its expanded form counts cells.
    provenance$rows_per_file <- length(x$strings) * nchar(x$strings[[1L]])
    attr(out, "ggchord_import") <- provenance
  }
  ggchord_mark_table(out, "grid")
}

#' @export
dim.ggchord_alignment <- function(x) c(length(x$rows), length(x$columns))

#' @export
dimnames.ggchord_alignment <- function(x) list(names(x$strings)[x$rows], as.character(x$columns))

#' @export
as.character.ggchord_alignment <- function(x, ...) {
  cols <- x$columns
  strings <- x$strings[x$rows]
  if (!length(cols)) return(setNames(rep("", length(strings)), names(strings)))
  if (length(cols) == 1L || all(diff(cols) == 1L))
    return(setNames(substr(strings, cols[1L], cols[length(cols)]), names(strings)))
  vapply(strings, function(s) paste0(substring(s, cols, cols), collapse = ""), character(1))
}

#' @export
print.ggchord_alignment <- function(x, ...) {
  cat(sprintf("Alignment: %d sequences x %d columns (%s)\n", nrow(x), ncol(x), x$alphabet))
  if (!nrow(x) || !ncol(x)) return(invisible(x))
  n <- min(nrow(x), 12L)
  ids <- rownames(x)[seq_len(n)]
  width <- min(ncol(x), max(12L, getOption("width") - max(nchar(ids)) - 4L))
  text <- as.character(x[seq_len(n), seq_len(width)])
  cat(paste(format(ids, justify = "left"), paste0(text, if (width < ncol(x)) "..." else "")), sep = "\n")
  if (n < nrow(x)) cat(sprintf("... %d further sequences\n", nrow(x) - n))
  invisible(x)
}

#' @export
`[.ggchord_alignment` <- function(x, i, j, ..., drop = FALSE) {
  take <- function(index, axis, keys) {
    if (is.character(index)) index <- match(index, keys)
    if (!is.logical(index) && (!is.numeric(index) || any(!is.finite(index)) || any(index != trunc(index))))
      ggchord_stop("Alignment indices must be integer, logical or valid names")
    if (is.logical(index) && !length(index) %in% c(0L, 1L, length(axis)))
      ggchord_stop("Alignment logical indices must match the displayed dimension")
    value <- axis[index]
    if (anyNA(value) || anyDuplicated(value))
      ggchord_stop("Alignment indices must select known rows or columns without duplicates")
    value
  }
  if (!missing(i)) x$rows <- take(i, x$rows, rownames(x))
  if (!missing(j)) {
    x$columns <- take(j, x$columns, colnames(x))
    if (is.unsorted(x$columns)) ggchord_stop("Select alignment columns in their original order")
  }
  x
}
