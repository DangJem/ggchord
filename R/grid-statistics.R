#' Expand unaligned sequences into grid cells
#'
#' Each sequence starts in display column one and keeps its own length. The
#' same column number in two rows makes no claim about their relationship.
#' For pre-aligned strings with gaps, use [as_ggchord_alignment()] followed by
#' [alignment_cells()] instead.
#'
#' @inheritParams as_ggchord_residues
#' @return A data frame with one row per observed character. `seq_id` identifies
#'   the row, `column` counts displayed characters from one and `pos` counts source
#'   positions from `start` (one by default). `letter` keeps its input case,
#'   `alphabet` names the alphabet, and `is_gap` is always false.
#' @export
#' @examples
#' fragments <- data.frame(
#'   seq_id = c("A", "B"), sequence = c("AcGT", "AG"), start = c(8, 21)
#' )
#' as_ggchord_grid(fragments, alphabet = "DNA")
as_ggchord_grid <- function(sequences, alphabet = "DNA") {
  ggchord_check_argument_names(sys.call(), sys.function())
  alphabet <- ggchord_grid_sequence_alphabet(sequences, alphabet)
  cells <- as_ggchord_residues(sequences, alphabet)
  cells$column <- sequence(rle(cells$seq_id)$lengths)
  cells$row_id <- cells$seq_id
  cells$is_gap <- rep(FALSE, nrow(cells))
  cells <- cells[c("seq_id", "row_id", "column", "pos", "letter", "alphabet", "is_gap")]
  attr(cells, "ggchord_conversion") <- list(format = "unaligned characters",
    alphabet = alphabet, coordinates = "one-based local columns and one-based source positions")
  ggchord_mark_table(cells, "grid")
}

ggchord_grid_sequence_alphabet <- function(sequences, alphabet) {
  alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  if (is.data.frame(sequences)) {
    ggchord_require_columns(sequences, c("seq_id", "sequence"), "as_ggchord_grid()")
    if ("alphabet" %in% names(sequences) && any(!sequences$alphabet %in% alphabet))
      ggchord_stop("as_ggchord_grid(): alphabet disagrees with the input table")
  }
  alphabet
}

# The first K symbols of the validated alphabets are the standard residues.
ggchord_canonical_letters <- function(alphabet) {
  head(ggchord_alphabet_letters(alphabet), if (alphabet == "AA") 20L else 4L)
}

ggchord_stat_cells <- function(alignment, caller, gap_chars = c("-", "."),
    require_alignment_id = TRUE, require_alphabet = TRUE, require_rectangular = TRUE) {
  if (missing(gap_chars)) gap_chars <- attr(alignment, "ggchord_gap_chars", exact = TRUE) %||% gap_chars
  gap_chars <- ggchord_validate_gap_chars(gap_chars, caller)
  if (inherits(alignment, "ggchord_alignment")) return(alignment_cells(alignment))
  required <- c(if (require_alignment_id) "alignment_id", ggchord_alignment_columns)
  ggchord_require_columns(alignment, required, caller)
  cells <- ggchord_alignment_cells(alignment, caller, gap_chars = gap_chars)
  if (!nrow(cells)) return(cells)
  alphabets <- unique(as.character(cells$alphabet))
  alphabets <- alphabets[!is.na(alphabets) & nzchar(alphabets)]
  if (require_alphabet && length(alphabets) != 1L)
    ggchord_stop(caller, ": use one declared alphabet ('DNA', 'RNA', or 'AA') for all rows")
  if (!require_alphabet && length(alphabets) > 1L)
    ggchord_stop(caller, ": use one alphabet for all rows")
  if (require_rectangular &&
      nrow(cells) != as.double(length(unique(cells$row_id))) * length(unique(cells$column)))
    ggchord_stop(caller, ": supply one observation per row and column, including observed gaps")
  cells
}

ggchord_stat_counts <- function(cells, margin) {
  # Keep column IDs and row IDs in input order, including non-contiguous views.
  address <- if (margin == "row") as.character(cells$row_id) else cells$column
  keys <- unique(address)
  declared <- unique(as.character(cells$alphabet[!is.na(cells$alphabet)]))
  alphabet <- if (length(declared)) declared[1L] else
    attr(cells, "ggchord_conversion")$alphabet %||% NA_character_
  n <- length(keys)
  # Gap identity has already been registered with the source position.
  # Count gaps before folding letter case: a custom gap may share the same
  # uppercase spelling as a genuine observed residue.
  at <- match(address, keys)
  gap <- cells$is_gap
  observed <- toupper(as.character(cells$letter[!gap]))
  symbols <- if (!is.na(alphabet) && alphabet %in% c("DNA", "RNA", "AA"))
    ggchord_alphabet_letters(alphabet) else unique(observed)
  matched <- match(observed, symbols)
  if (anyNA(matched)) ggchord_stop(
    "alignment statistics: character(s) outside declared alphabet and gap_chars: ",
    paste(unique(as.character(cells$letter[!gap][is.na(matched)])), collapse = ", "))
  index <- at[!gap] + n * (matched - 1L)
  counts <- matrix(tabulate(index, nbins = n * length(symbols)), nrow = n,
    ncol = length(symbols), dimnames = list(NULL, symbols))
  gaps <- tabulate(at[gap], nbins = n)
  if (length(attr(cells, "ggchord_gap_chars", exact = TRUE) %||% c("-", ".")))
    gaps <- as.double(gaps)
  key <- if (margin == "row") data.frame(row_id = keys) else data.frame(column = keys)
  if ("alignment_id" %in% names(cells)) key$alignment_id <- rep(unique(cells$alignment_id), length.out = n)
  if (margin == "row") key$seq_id <- cells$seq_id[match(keys, cells$row_id)]
  ggchord_stat_count_table(counts, gaps, alphabet, key)
}

ggchord_stat_count_table <- function(counts, gaps, alphabet, key) {
  n <- nrow(counts)
  known <- !is.na(alphabet) && alphabet %in% c("DNA", "RNA", "AA")
  canonical <- if (known) counts[, ggchord_canonical_letters(alphabet), drop = FALSE] else counts
  nongap <- rowSums(counts)
  valid <- rowSums(canonical)
  stops <- if (known && alphabet == "AA") counts[, "*"] else integer(n)
  summary <- data.frame(alphabet = rep(if (known) alphabet else NA_character_, n),
    n_total = nongap + gaps, n_gap = gaps, n_nongap = nongap,
    n_canonical = valid, n_ambiguous = if (known) nongap - valid - stops else integer(n),
    n_stop = stops, stringsAsFactors = FALSE)
  frequencies <- if (ncol(canonical)) canonical / replace(valid, valid == 0, NA_real_) else
    matrix(numeric(0), nrow = n, ncol = 0)
  list(summary = cbind(key, summary), counts = counts, canonical = canonical,
    frequencies = frequencies)
}

ggchord_check_correction <- function(correction) {
  if (!is.logical(correction) || length(correction) != 1L || is.na(correction))
    ggchord_stop("correction must be TRUE or FALSE")
}

ggchord_information <- function(entropy, k, n, correction) {
  ggchord_check_correction(correction)
  bias <- if (correction) (k - 1) / (2 * log(2) * n) else 0
  pmax(0, log2(k) - entropy - bias)
}

# Both the consensus and the legacy majority fraction count ambiguous
# characters literally. Only the canonical alphabet enters the entropy.
ggchord_stat_summary <- function(x, correction) {
  out <- x$summary
  counts <- x$counts
  if (ncol(counts) > 0L && nrow(counts) > 0L) {
    first <- max.col(counts, ties.method = "first")
    peak <- counts[cbind(seq_len(nrow(out)), first)]
    consensus <- colnames(counts)[first]
    consensus[rowSums(counts == peak) > 1L] <- "+"
    consensus[out$n_nongap == 0] <- "-"
  } else {
    peak <- integer(nrow(out))
    consensus <- rep("-", nrow(out))
  }
  out$occupancy <- out$n_nongap / out$n_total
  out$gap_fraction <- out$n_gap / out$n_total
  out$consensus <- consensus
  out$majority_count <- peak
  out$majority_fraction <- peak / out$n_total
  out$majority_frequency <- peak / replace(out$n_nongap, out$n_nongap == 0, NA_real_)
  p <- x$frequencies
  if (ncol(p) > 0L) {
    out$entropy <- -rowSums(p * log2(replace(p, p == 0, 1)))
    out$information_content <- ggchord_information(out$entropy, ncol(p), out$n_canonical, correction)
  } else {
    out$entropy <- rep(NA_real_, nrow(out))
    out$information_content <- rep(NA_real_, nrow(out))
  }
  attr(out, "ggchord_statistics") <- list(weight = "equal", correction = correction,
    consensus = "literal non-gap symbols", majority_fraction = "n_total",
    majority_frequency = "n_nongap", occupancy = "n_total", entropy = "n_canonical")
  out
}

#' Count standard residues in each alignment column
#'
#' @param alignment An existing [as_ggchord_alignment()] object or a rectangular
#'   [alignment_cells()] table with one observation per row and column. Select
#'   rows and columns before computing the summary. Missing cells are rejected.
#' @param gap_chars Single-character symbols treated as alignment gaps in
#'   cell tables. Matching gap symbols is case-sensitive. If omitted, a
#'   registered gap declaration takes precedence over the default.
#' @param require_alignment_id Whether plain cell tables must include an
#'   `alignment_id` column.
#' @return A data frame with a row for each original `column` and standard
#'   `letter`, including zero counts. `frequency` divides `count` by
#'   `n_canonical`, with missing frequencies where this denominator is zero.
#'   The alphabet and counts of all observations, gaps, nongap residues,
#'   standard residues, ambiguous or rare codes and stops accompany each row.
#' @details Each displayed sequence has equal weight. The four standard
#'   nucleotides or twenty standard amino acids form the frequency alphabet.
#'   Gaps (by default `-` and `.`), ambiguous codes, rare amino acids O and U, and
#'   protein stops do not contribute to the standard residue frequencies.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ATNG"), "DNA")
#' alignment_frequencies(aln[, 2:3])
alignment_frequencies <- function(alignment, gap_chars = c("-", "."),
    require_alignment_id = TRUE) {
  ggchord_check_argument_names(sys.call(), sys.function())
  if (missing(gap_chars)) gap_chars <- attr(alignment, "ggchord_gap_chars", exact = TRUE) %||% gap_chars
  cells <- ggchord_stat_cells(alignment, "alignment_frequencies()",
    gap_chars = gap_chars, require_alignment_id = require_alignment_id, require_alphabet = TRUE)
  x <- ggchord_stat_counts(cells, "column")
  k <- ncol(x$canonical)
  out <- x$summary[rep(seq_len(nrow(x$summary)), each = k), , drop = FALSE]
  out$letter <- rep(colnames(x$canonical), nrow(x$summary))
  out$count <- as.vector(t(x$canonical))
  out$frequency <- as.vector(t(x$frequencies))
  rownames(out) <- NULL
  attr(out, "ggchord_statistics") <- list(weight = "equal", frequency = "n_canonical",
    symbols = "standard residues only")
  out
}

#' Summarise an existing alignment by column or row
#'
#' @inheritParams alignment_frequencies
#' @param margin Use `"column"` to group by the original `column` or `"row"` to
#'   group by `row_id`. Group order follows the input.
#' @param correction Apply the small-sample correction to information in bits.
#'   The default is false. With `K` standard symbols and `n_canonical`
#'   observations, subtract `(K - 1) / (2 * log(2) * n_canonical)` from
#'   `log2(K) - entropy` and truncate the result at zero.
#' @return A data frame of equal-weight summaries. `n_total` includes gaps.
#'   `n_nongap` counts all other symbols, partitioned into `n_canonical`,
#'   `n_ambiguous` (including rare amino acids) and `n_stop`. `occupancy`
#'   and `gap_fraction` divide the nongap and gap counts by `n_total`.
#'   `majority_fraction` divides the largest literal nongap count by `n_total`,
#'   and `majority_frequency` divides it by `n_nongap`. `entropy` and
#'   `information_content` use standard residues and a uniform background.
#'   Rates with zero denominators and information without data are missing.
#' @details Case is ignored. Ambiguity codes count as literal votes for
#'   `consensus` only, alongside other nongap symbols. A tie gives `+` and a
#'   column of gaps gives `-`. Entropy uses base two and the frequencies from
#'   [alignment_frequencies()]. Rows and columns retain their source keys.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ATNG"), "DNA")
#' alignment_statistics(aln)
#' alignment_statistics(aln, margin = "row", correction = TRUE)
alignment_statistics <- function(alignment, margin = "column", correction = FALSE) {
  ggchord_check_argument_names(sys.call(), sys.function())
  margin <- ggchord_match_choice(margin, c("column", "row"), "margin")
  cells <- ggchord_stat_cells(alignment, "alignment_statistics()")
  ggchord_stat_summary(ggchord_stat_counts(cells, margin), correction)
}

#' Compare observed characters with an alignment reference row
#'
#' @inheritParams alignment_frequencies
#' @param reference A single displayed row ID.
#' @return Differing cells with their original column and nullable source
#'   position, plus `reference`, `reference_letter`, `reference_pos` and
#'   `difference` (a substitution, an insertion relative to a gap in the
#'   reference, or a deletion relative to a letter in the reference).
#' @details Comparisons ignore case and treat both gap symbols as equivalent.
#'   Ambiguous letters compare literally. These are display differences only.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ATNG"), "DNA")
#' alignment_differences(aln, reference = "A")
alignment_differences <- function(alignment, reference) {
  ggchord_check_argument_names(sys.call(), sys.function())
  cells <- ggchord_stat_cells(alignment, "alignment_differences()")
  if (!is.character(reference) || length(reference) != 1L || is.na(reference) ||
      !nzchar(reference) || (nrow(cells) && !reference %in% cells$row_id))
    ggchord_stop("alignment_differences(): reference must name one displayed alignment row")
  ref <- cells[cells$row_id == reference, , drop = FALSE]
  index <- match(cells$column, ref$column)
  keep <- (cells$is_gap != ref$is_gap[index]) |
    (!cells$is_gap & toupper(cells$letter) != toupper(ref$letter[index]))
  out <- cells[keep, , drop = FALSE]
  out$reference <- rep(reference, nrow(out))
  out$reference_letter <- as.character(ref$letter[index[keep]])
  out$reference_pos <- ref$pos[index[keep]]
  out$difference <- rep("substitution", nrow(out))
  out$difference[out$is_gap] <- "deletion"
  out$difference[ref$is_gap[index[keep]]] <- "insertion"
  rownames(out) <- NULL
  out
}

#' Summarise the composition of unaligned sequences
#'
#' @inheritParams as_ggchord_residues
#' @return A data frame with one row per sequence in input order. It includes
#'   the counts and rates described in [alignment_statistics()] and columns
#'   such as `n_A` and `frequency_A` for each standard residue. Frequencies use
#'   `n_canonical` as denominator. `modal_letter` is a literal nongap mode
#'   (`+` for a tie), not a consensus across homologous sites.
#' @export
#' @examples
#' sequence_statistics(c(A = "ACGU", B = "GUUNN"), alphabet = "RNA")
sequence_statistics <- function(sequences, alphabet = "DNA") {
  ggchord_check_argument_names(sys.call(), sys.function())
  alphabet <- ggchord_grid_sequence_alphabet(sequences, alphabet)
  records <- ggchord_residue_records(sequences, alphabet, "as_ggchord_residues()")$letters
  symbols <- ggchord_alphabet_letters(alphabet)
  counts <- t(vapply(records, function(letters)
    tabulate(match(toupper(letters), symbols), nbins = length(symbols)), integer(length(symbols))))
  dimnames(counts) <- list(NULL, symbols)
  key <- data.frame(row_id = names(records), seq_id = names(records))
  x <- ggchord_stat_count_table(counts, numeric(length(records)), alphabet, key)
  out <- ggchord_stat_summary(x, FALSE)
  names(out)[names(out) == "consensus"] <- "modal_letter"
  out$row_id <- NULL
  definition <- attr(out, "ggchord_statistics")
  names(definition)[names(definition) == "consensus"] <- "modal_letter"
  attr(out, "ggchord_statistics") <- definition
  for (symbol in colnames(x$canonical)) {
    out[[paste0("n_", symbol)]] <- x$canonical[, symbol]
    out[[paste0("frequency_", symbol)]] <- x$frequencies[, symbol]
  }
  out
}

ggchord_grid_consensus_data <- function(alignment, gap_chars = c("-", "."), aligned = TRUE) {
  cells <- ggchord_stat_cells(alignment, "geom_consensus()",
    gap_chars = gap_chars, require_alignment_id = FALSE, require_alphabet = FALSE,
    require_rectangular = aligned)
  out <- ggchord_stat_summary(ggchord_stat_counts(cells, "column"), FALSE)
  out$row_id <- rep("Consensus", nrow(out))
  out$pos <- rep(NA_real_, nrow(out))
  out$letter <- out$consensus
  out$is_gap <- out$n_nongap == 0
  out$conservation <- out$majority_fraction
  out
}
