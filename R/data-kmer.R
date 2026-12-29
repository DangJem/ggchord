#' Find every pair of matching word starts for a sequence dot plot
#'
#' Compare linear windows of exactly `k` residues, moving one position at a
#' time. For each repeated word all combinations of query and subject starts
#' are returned. A match is evidence of a shared word. It carries no alignment
#' score or statistical significance.
#'
#' @param query,subject Named character vectors, data frames containing
#'   `seq_id` and `sequence`, or named Biostrings DNA, RNA or AA string sets.
#'   Each ID must have a single sequence and origin. A data frame can specify
#'   `start`, the one-based source position of its first character. Strings
#'   are literal sequences. Read files first with a sequence reader.
#'   With `subject = NULL`, compare all ordered pairs in `query`, including
#'   each sequence against itself.
#' @param k Positive integer giving the word width.
#' @param alphabet One of `"DNA"`, `"RNA"` or `"AA"`. Typed inputs must agree.
#' @param strand Compare the query to the forward subject (`"forward"`), its
#'   reverse complement (`"reverse"`), or both (`"both"`). The default
#'   `"auto"` selects both for nucleotides and forward only for proteins.
#'   Proteins support only forward matches.
#' @param max_matches Finite positive integer limiting output rows. An exact
#'   count above this limit triggers an error before expanding the pairs.
#' @details Only unambiguous windows of standard residues are compared,
#'   ignoring case. Gaps (`-` or `.`), ambiguous codes, rare amino acid codes
#'   and stops interrupt windows without renumbering later characters. No
#'   window wraps across the end of a string. Each direction is a separate
#'   observation, including both directions of a reverse-complement palindrome.
#' @return A data frame in query ID, query position, subject ID, subject
#'   position and direction order. `seq_id`, `pos`, `seq_id2` and `pos2`
#'   locate the one-based, lower start on each original forward reference.
#'   Each window ends at its start plus `k - 1`. Columns `k`, `direction`
#'   (`+` or `-`) and uppercase `word` in query orientation describe the
#'   match. The same columns are present for zero matches. The
#'   `ggchord_conversion` attribute records the matching settings.
#' @seealso [geom_dotplot_point()], [geom_dotplot_segment()], [coord_dotplot()]
#' @export
#' @examples
#' fragments <- data.frame(seq_id = c("A", "B"), sequence = c("ACATAC", "GTATGT"))
#' matches <- find_kmer_matches(fragments[1, ], fragments[2, ], k = 2,
#'   alphabet = "DNA", strand = "both", max_matches = 100)
#' ggchord(
#'   data.frame(seq_id = fragments$seq_id, length = 6),
#'   aes(seq_id = seq_id, length = length)
#' ) +
#'   geom_dotplot_point(
#'     aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = direction),
#'     data = matches
#'   ) +
#'   layout_dotplot(x_order = "A", y_order = "B") +
#'   coord_dotplot()
find_kmer_matches <- function(query, subject = NULL, k, alphabet = "DNA",
                              strand = "auto", max_matches = 5000000) {

  ggchord_check_argument_names(sys.call(), sys.function())
  caller <- "find_kmer_matches()"
  alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
  strand <- ggchord_match_choice(strand, c("auto", "forward", "reverse", "both"), "strand")
  if (strand == "auto") strand <- if (alphabet == "AA") "forward" else "both"
  if (alphabet == "AA" && strand != "forward")
    ggchord_stop(caller, ": protein sequences support only forward matches")
  if (missing(k) || length(k) != 1L || !is.null(dim(k)) ||
      !is.numeric(k) || !is.finite(k) || k < 1 || k != floor(k) || k > .Machine$integer.max)
    ggchord_stop(caller, ": k must be a positive integer word width")
  k <- as.integer(k)
  if (length(max_matches) != 1L || !is.null(dim(max_matches)))
    ggchord_stop(caller, ": max_matches must be a single finite positive integer")
  max_matches <- ggchord_project_integer(max_matches, "max_matches", caller)
  query <- ggchord_word_records(query, alphabet, "query")
  same <- is.null(subject)
  if (!same) {
    subject <- ggchord_word_records(subject, alphabet, "subject")
    j <- match(query$seq_id, subject$seq_id)
    if (any(!is.na(j) & (query$sequence != subject$sequence[j] | query$start != subject$start[j])))
      ggchord_stop(caller, ": conflicting source definitions for the same accession")
  }

  q <- ggchord_word_windows(query, k, alphabet)
  s <- if (same) q else ggchord_word_windows(subject, k, alphabet)
  if (strand != "forward") {
    reverse <- ggchord_word_windows(if (same) query else subject, k, alphabet, reverse = TRUE)
    if (strand == "both") {
      # Interleave directions so a palindrome keeps both rows at its source start.
      s <- rbind(s, reverse)[as.vector(rbind(seq_len(nrow(s)), nrow(s) + seq_len(nrow(s)))), ]
    } else s <- reverse
  }

  # Integer keys group all occurrences of the same word. Stable radix ordering
  # preserves source order inside each group. Only counts are needed until the
  # entire output (all inputs and directions) has passed the size guard.
  dictionary <- unique(s$word)
  key <- match(s$word, dictionary)
  group <- match(q$word, dictionary, nomatch = length(dictionary) + 1L)
  sizes <- tabulate(key, nbins = length(dictionary) + 1L)
  counts <- sizes[group]
  total <- sum(as.double(counts))
  if (total > max_matches) {
    ggchord_stop(caller, ": ", format(total, scientific = FALSE), " matches exceed max_matches = ",
      format(max_matches, scientific = FALSE),
      ". Increase k, compare fewer sequences or explicitly raise max_matches.")
  }
  starts <- cumsum(as.double(sizes)) - sizes + 1
  qi <- rep.int(seq_along(counts), counts)
  si <- order(key, method = "radix")[sequence(counts, from = starts[group])]
  unit <- if (identical(alphabet, "AA")) "aa" else "bp"
  result <- data.frame(seq_id = q$seq_id[qi], pos = q$pos[qi],
    seq_id2 = s$seq_id[si], pos2 = s$pos[si], k = rep.int(k, total),
    direction = s$direction[si], word = q$word[qi],
    seq_unit = rep.int(unit, total), seq_unit2 = rep.int(unit, total),
    stringsAsFactors = FALSE)
  attr(result, "ggchord_conversion") <- list(method = "exact indexed linear windows",
    k = k, alphabet = alphabet, strand = strand, step = 1L,
    coordinates = "one-based forward source window starts",
    ambiguity = "skip windows containing nonstandard residues or gaps")
  ggchord_mark_table(result, "point_link")
}

ggchord_word_records <- function(x, alphabet, side) {
  caller <- paste0("find_kmer_matches() ", side)
  if (inherits(x, c("DNAStringSet", "RNAStringSet", "AAStringSet"))) {
    if (!inherits(x, paste0(alphabet, "StringSet")))
      ggchord_stop(caller, ": alphabet disagrees with the Biostrings object")
    x <- as.character(x)
  }
  if (is.data.frame(x)) {
    ggchord_require_columns(x, c("seq_id", "sequence"), caller)
    ids <- ggchord_conversion_ids(x$seq_id, caller)
    values <- x$sequence
    starts <- x[["start"]]
  } else {
    ids <- names(x)
    values <- x
    starts <- NULL
  }
  if (!is.character(values) || !is.null(dim(values)) || anyNA(values) ||
      length(ids) != length(values) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    ggchord_stop(caller, ": supply strings with unique, nonempty sequence IDs")
  values <- chartr("abcdefghijklmnopqrstuvwxyz", "ABCDEFGHIJKLMNOPQRSTUVWXYZ", unname(values))
  allowed <- paste0(ggchord_alphabet_letters(alphabet), collapse = "")
  if (any(grepl(paste0("[^", allowed, ".-]"), values)))
    ggchord_stop(caller, ": character outside the declared alphabet")
  starts <- ggchord_project_integer(starts %||% rep(1, length(ids)), "start", caller)
  if (is.data.frame(x) && !is.null(dim(x[["start"]])))
    ggchord_stop(caller, ": supply one start per sequence")
  if (any(starts > (2^53 - 1) - pmax(0, nchar(values) - 1)))
    ggchord_stop(caller, ": window exceeds the range of exact source coordinates")
  records <- data.frame(seq_id = ids, sequence = values, start = starts, stringsAsFactors = FALSE)
  records[order(ids, method = "radix"), , drop = FALSE]
}

ggchord_word_windows <- function(records, k, alphabet, reverse = FALSE) {
  if (!nrow(records)) return(data.frame(seq_id = character(), pos = numeric(),
    word = character(), direction = character()))
  canonical <- switch(alphabet, DNA = "ACGT", RNA = "ACGU", AA = "ACDEFGHIKLMNPQRSTVWY")
  pieces <- lapply(seq_len(nrow(records)), function(i) {
    value <- records$sequence[i]
    n <- nchar(value)
    n_win <- n - k + 1L
    if (n_win <= 0L) {
      return(data.frame(seq_id = character(), pos = numeric(),
        word = character(), direction = character(), stringsAsFactors = FALSE))
    }
    pos <- seq_len(n_win)
    index <- pos
    if (reverse) {
      value <- ggchord_alignment_complement(
        paste0(rev(strsplit(value, "", fixed = TRUE)[[1L]]), collapse = ""), alphabet)
      index <- rev(pos)
    }
    raw_bytes <- charToRaw(value)
    valid_bytes <- charToRaw(canonical)
    bad <- !(raw_bytes %in% valid_bytes)
    cs_bad <- c(0L, cumsum(bad))
    # O(n) exact valid-window test instead of O(n*k) regex scanning
    keep <- (cs_bad[index + k] - cs_bad[index]) == 0L
    if (!any(keep)) {
      return(data.frame(seq_id = character(), pos = numeric(),
        word = character(), direction = character(), stringsAsFactors = FALSE))
    }
    idx_k <- index[keep]
    pos_k <- pos[keep]
    list2DF(list(
      seq_id = rep.int(records$seq_id[i], length(pos_k)),
      pos = records$start[i] + (pos_k - 1),
      word = substring(value, idx_k, idx_k + (k - 1L)),
      direction = rep.int(if (reverse) "-" else "+", length(pos_k))
    ))
  })
  ggchord_rbind_fill(pieces)
}
