# Source characters and alignment columns are distinct coordinate spaces.
ggchord_alignment_complement <- function(x, alphabet) {
  if (alphabet == "AA") return(x)
  from <- if (alphabet == "DNA") "ACGTRYSWKMBDHVN" else "ACGURYSWKMBDHVN"
  to <- if (alphabet == "DNA") "TGCAYRSWMKVHDBN" else "UGCAYRSWMKVHDBN"
  chartr(paste0(from, tolower(from)), paste0(to, tolower(to)), x)
}

ggchord_alignment_invalid_length <- function(value) {
  if (!is.numeric(value)) return(!is.na(value))
  is.nan(value) | (!is.na(value) &
    (!is.finite(value) | value < 1 | value > 2^53 - 1 | value != floor(value)))
}

#' Adapt aligned characters with exact source positions
#'
#' Accepts an existing alignment, never computes one. Equal character counts
#' are necessary but do not establish homology. Each input character has a
#' column number (`column`). The characters `-` and `.` are retained gaps with missing
#' `pos`. Case and ambiguous symbols are retained. Lowercase
#' characters consume positions: this is not an A3M insertion parser.
#'
#' Without `source_data`, positions count from one in each ungapped input
#' fragment on the forward strand. They are not complete-genome coordinates.
#' Optional source metadata declares the first nongap position and direction.
#' Negative-strand positions decrease. Already aligned strings must be in
#' alignment orientation: they are never automatically reversed. If a full
#' source string is supplied, characters are verified against that string;
#' DNA/RNA use the complement on the negative strand, AA only reverses order.
#' Missing full source strings mean unverified characters, not invented data.
#'
#' @param sequences Named character vector of aligned strings, or a data frame
#'   with unique `row_id` and character `sequence`. All strings must have the
#'   same positive width. Named
#'   Biostrings DNA/RNA/AA string sets and multiple alignments are also accepted.
#'   Masked rows and columns are hidden while retaining their original addresses.
#' @param alphabet For a typed Biostrings object, NULL uses its alphabet. Otherwise supply `"DNA"`, `"RNA"` or `"AA"`. IUPAC nucleotide
#'   ambiguity codes and protein ambiguity/rare-residue codes are accepted;
#'   `*` is accepted only for AA. The alphabet is never guessed.
#' @param source_data Optional data frame with one row per alignment `row_id`,
#'   `start` (first nongap source coordinate) and `strand` (`"+"` or `"-"`).
#'   Optional `seq_id` declares a different source ID; optional character
#'   `sequence` supplies the full forward source for verification. Optional
#'   `source_length` gives the full source length as a positive exact integer.
#'   Linear nongap positions must be within a declared length. A supplied full
#'   sequence determines the source length. If both length and full sequence
#'   are supplied, they must agree. Input metadata is retained
#'   in the `ggchord_conversion` attribute.
#' @param alignment_id Nonempty identifier for this alignment. Use distinct IDs for
#'   independently prepared alignments that will be stored together.
#' @param circular Explicit logical declaration that every source is circular,
#'   default FALSE. Requires source_data with full source_length or full sequence.
#'   Coordinates wrap at that length in the declared strand direction; nongap
#'   characters may cover at most one complete tour. Adds source_circular and
#'   source_length columns. A circular plot never activates this conversion.
#' @return A compact alignment object. Printing shows one gapped string per
#'   row. Use `alignment[rows, columns]` to select a view and [alignment_cells()]
#'   to extract individual observations with their original source positions.
#'   Column subscripts count within the current view. Negative strands, circular
#'   origins and input file provenance remain available after selection.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G", B = "ACTG"), alphabet = "DNA")
#' ggchord(aln) +
#'   geom_grid() +
#'   coord_grid()
as_ggchord_alignment <- function(sequences, alphabet = NULL, source_data = NULL, circular = FALSE,
                                 alignment_id = "alignment") {
  caller <- "as_ggchord_alignment()"
  if (!is.character(alignment_id) || length(alignment_id) != 1L || is.na(alignment_id) || !nzchar(trimws(alignment_id)))
    ggchord_stop(caller, ": alignment_id must be a nonempty string")
  hidden_rows <- hidden_cols <- integer()
  types <- c("DNA", "RNA", "AA")
  typed <- types[vapply(types, function(type) inherits(sequences, paste0(type, "StringSet")) ||
    inherits(sequences, paste0(type, "MultipleAlignment")), logical(1))]
  if (length(typed)) {
    ggchord_conversion_require("Biostrings", caller)
    if (!is.null(alphabet) && !identical(alphabet, typed))
      ggchord_stop(caller, ": alphabet disagrees with the Biostrings object")
    alphabet <- typed
    if (inherits(sequences, paste0(typed, "MultipleAlignment"))) {
      hidden_rows <- as.integer(Biostrings::rowmask(sequences))
      hidden_cols <- as.integer(Biostrings::colmask(sequences))
      sequences <- Biostrings::unmasked(sequences)
    }
    sequences <- as.character(sequences)
  }
  if (is.null(alphabet)) ggchord_stop(caller, ": declare DNA, RNA or AA for untyped strings")
  alphabet <- ggchord_match_arg(alphabet, types)
  strings <- if (is.data.frame(sequences)) {
    ggchord_require_columns(sequences, c("row_id", "sequence"), caller)
    setNames(sequences$sequence, as.character(sequences$row_id))
  } else sequences
  ids <- names(strings)
  if (!is.character(strings) || !length(strings) || anyNA(strings) || any(!nzchar(strings)) ||
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    ggchord_stop(caller, ": supply nonempty strings with unique accession IDs")
  widths <- nchar(strings)
  if (length(unique(widths)) != 1L)
    ggchord_stop(caller, ": aligned strings must have the same positive width")
  allowed <- paste0(ggchord_alphabet_letters(alphabet), collapse = "")
  if (any(grepl(paste0("[^", allowed, ".-]"), toupper(strings))))
    ggchord_stop(caller, ": character outside the declared alphabet")
  if (!is.logical(circular) || length(circular) != 1L || is.na(circular))
    ggchord_stop(caller, ": circular must be TRUE or FALSE")
  if (circular && is.null(source_data))
    ggchord_stop(caller, ": circular coordinates require explicit source_data")
  metadata <- source_data
  if (is.null(metadata)) metadata <- data.frame(row_id = ids, start = 1, strand = "+")
  ggchord_require_columns(metadata, c("row_id", "start", "strand"), caller)
  if (nrow(metadata) != length(ids) || anyNA(metadata$row_id) ||
      anyDuplicated(as.character(metadata$row_id)) || !setequal(as.character(metadata$row_id), ids))
    ggchord_stop(caller, ": source_data must have exactly one matching row per accession")
  metadata <- as.data.frame(metadata[match(ids, as.character(metadata$row_id)), , drop = FALSE])
  if (!is.numeric(metadata$start) || any(!is.finite(metadata$start)) ||
      any(metadata$start < 1 | metadata$start != floor(metadata$start) | metadata$start > 2^53 - 1) ||
      anyNA(metadata$strand) || any(!metadata$strand %in% c("+", "-")))
    ggchord_stop(caller, ": source starts must be positive integral coordinates and strands must be + or -")
  if (!"seq_id" %in% names(metadata)) metadata$seq_id <- ids
  if (anyNA(metadata$seq_id) || any(!nzchar(as.character(metadata$seq_id))))
    ggchord_stop(caller, ": source accession IDs must be nonempty")
  if ("sequence" %in% names(metadata) &&
      (!is.character(metadata$sequence) || anyNA(metadata$sequence)))
    ggchord_stop(caller, ": full source strings must be nonmissing character values")
  declared_length <- metadata[["source_length"]]
  source_length <- rep(NA_real_, nrow(metadata))
  if (!is.null(declared_length)) {
    invalid <- ggchord_alignment_invalid_length(declared_length)
    if (any(invalid)) ggchord_stop(caller, ": source_length must be a positive exact integer for ",
      paste(ids[invalid], collapse = ", "))
    source_length <- as.numeric(declared_length)
  }
  if ("sequence" %in% names(metadata)) {
    actual_length <- nchar(metadata$sequence, type = "chars")
    if (any(actual_length < 1))
      ggchord_stop(caller, ": full source strings must be nonempty")
    conflict <- !is.na(source_length) & source_length != actual_length
    if (any(conflict)) ggchord_stop(caller, ": source_length disagrees with the full source string for ",
      paste(ids[conflict], collapse = ", "))
    # A supplied full sequence determines the reference length in either
    # topology, even when the observed alignment covers only a small window.
    source_length <- as.numeric(actual_length)
    first <- match(as.character(metadata$seq_id), as.character(metadata$seq_id))
    different <- which(metadata$sequence != metadata$sequence[first])
    if (any(toupper(metadata$sequence[different]) !=
        toupper(metadata$sequence[first[different]])))
      ggchord_stop(caller, ": conflicting full source strings for one source sequence")
  }
  if (circular && (anyNA(source_length) || any(source_length < 1 | metadata$start > source_length)))
    ggchord_stop(caller, ": circular source_data requires exact full source_length (or full sequence) and start within it")
  known_len <- which(!is.na(source_length))
  if (length(known_len) > 1L) {
    first_len <- known_len[match(as.character(metadata$seq_id[known_len]), as.character(metadata$seq_id[known_len]))]
    if (any(source_length[known_len] != source_length[first_len]))
      ggchord_stop(caller, ": conflicting source_length declarations for one source sequence")
  }
  if (any(!is.na(source_length))) metadata$source_length <- source_length
  gaps <- lapply(gregexpr("[-.]", strings), function(at)
    if (at[1L] < 0L) integer() else as.integer(at))
  for (i in seq_along(ids)) {
    n <- widths[i] - length(gaps[[i]])
    if (!n) next  # A completely gapped row has no source positions to verify.
    start <- metadata$start[i]
    negative <- metadata$strand[i] == "-"
    if (circular && n > source_length[i])
      ggchord_stop(caller, ": circular record may not revisit a source position: ", ids[i])
    if (!circular && (if (negative) start < n else start > (2^53 - 1) - (n - 1)))
      ggchord_stop(caller, ": source interval lies outside positive exact coordinates: ", ids[i])
    last <- ggchord_alignment_pos(n - 1, start, negative, circular, source_length[i])
    if (!is.na(source_length[i]) && max(start, last) > source_length[i])
      ggchord_stop(caller, ": source interval exceeds source_length for ", ids[i])
    if ("sequence" %in% names(metadata)) {
      pos <- ggchord_alignment_pos(seq_len(n) - 1, start, negative, circular, source_length[i])
      if (max(pos) > nchar(metadata$sequence[i]))
        ggchord_stop(caller, ": source interval exceeds full source string: ", ids[i])
      observed <- substring(metadata$sequence[i], pos, pos)
      if (negative) observed <- ggchord_alignment_complement(observed, alphabet)
      if (toupper(paste0(observed, collapse = "")) != toupper(gsub("[-.]", "", strings[i])))
        ggchord_stop(caller, ": aligned characters disagree with the declared full source: ", ids[i])
    }
  }
  alignment <- structure(list(strings = strings, gaps = gaps, alphabet = alphabet, alignment_id = alignment_id,
    source = metadata, circular = circular, scope = if (is.null(source_data)) "fragment" else "source",
    rows = setdiff(seq_along(strings), hidden_rows), columns = setdiff(seq_len(widths[1L]), hidden_cols)),
    class = "ggchord_alignment")
  attr(alignment, "ggchord_conversion") <- list(format = "aligned characters", alphabet = alphabet,
    source_data = metadata, source_input = sequences,
    coordinates = "one-based alignment columns and nullable one-based source positions")
  alignment
}

ggchord_alignment_pos <- function(offset, start, negative, circular, source_length) {
  if (!circular) return(if (negative) start - offset else start + offset)
  # Keep all intermediate values within the exact source coordinate range.
  if (negative) ifelse(offset < start, start - pmin(offset, start - 1), source_length - (offset - start))
  else ifelse(offset <= source_length - start, start + pmin(offset, source_length - start), offset - (source_length - start))
}

#' Read an existing character alignment from FASTA
#'
#' All records must have an equal positive width. Gaps occupy alignment
#' columns without receiving source residue positions. Without explicit
#' source mapping, reported source positions refer to local input fragments.
#'
#' @param file One local aligned FASTA path.
#' @param alphabet For a typed Biostrings object, NULL uses its alphabet. Otherwise supply DNA, RNA, or AA.
#' @param source_data Optional source-coordinate metadata as in
#'   [as_ggchord_alignment()].
#' @param circular Whether the explicit source positions can cross a known
#'   circular origin.
#' @param keep_source_file Whether to include a row-level file path.
#' @return A compact alignment object with one string per sequence. [alignment_cells()]
#'   expands the selected rows and columns, including input line and optional file.
#' @export
#' @examples
#' f <- tempfile(fileext = ".fa")
#' writeLines(c(">A", "AC-G", ">B", "ACTG"), f)
#' aln <- read_aligned_fasta(f, alphabet = "DNA")
#' unlink(f)
read_aligned_fasta <- function(file, alphabet, source_data = NULL, circular = FALSE, keep_source_file = FALSE) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !file.exists(file) || dir.exists(file))
    ggchord_stop("read_aligned_fasta(): supply a single existing file")
  if (!is.logical(keep_source_file) || length(keep_source_file) != 1L || is.na(keep_source_file))
    ggchord_stop("read_aligned_fasta(): keep_source_file must be TRUE or FALSE")
  sequences <- read_fasta_lengths_single(file, keep_sequence = TRUE, allow_gaps = TRUE)
  result <- as_ggchord_alignment(setNames(sequences$sequence, sequences$seq_id),
    alphabet, source_data, circular = circular, alignment_id = basename(file))
  result$source$.source_line <- sequences$.source_line
  if (keep_source_file) result$source$.source_file <- file
  attr(result, "ggchord_import") <- list(format = "aligned FASTA", files = file,
    rows_per_file = length(result$strings),
    input_coordinates = "aligned characters; no genomic coordinate conversion",
    output_coordinates = "1-based alignment columns and nullable 1-based source positions")
  result
}

#' Look up exact source positions and alignment columns
#' @param alignment A character table or a registered character plot.
#' @param positions Query table with seq_id/pos or
#'   row_id/column, according to from.
#' @param from,to The input and output spaces, source or alignment.
#' @param instance Optional accession of a specific alignment row.
#' @return A correspondence table retaining all matching rows, query IDs and
#'   explicit reasons for gaps and missing positions. When available,
#'   `source_scope` distinguishes full-source coordinates from local fragment
#'   positions, and `source_verified` records character verification. Changing
#'   the gap pattern without declaring new `source_pos` values invalidates the
#'   source registration of affected rows. For focused data it includes the
#'   original `alignment_row`, `locus_id` and `local_position`.
#' @export
#' @examples
#' aln <- as_ggchord_alignment(c(A = "AC-G"), alphabet = "DNA")
#' map_alignment_position(aln,
#'   data.frame(row_id = "A", column = 3),
#'   from = "alignment", to = "source")
map_alignment_position <- function(alignment, positions, from = "source",
    to = "alignment", instance = NULL) {
  caller <- "map_alignment_position()"
  spaces <- c("source", "alignment")
  from <- ggchord_match_arg(from, spaces)
  to <- ggchord_match_arg(to, spaces)
  data <- if (inherits(alignment, "ggchord_alignment")) {
    alignment_cells(alignment)
  } else if (inherits(alignment, "ggchord_measured_layout")) {
    leaf <- alignment$result$leaf
    if (is.null(leaf) || is.null(leaf$built$plot$ggchord_alignment))
      ggchord_stop(caller, ": supply a measured coord_grid() layout or alignment table")
    leaf$built$plot$ggchord_alignment
  } else alignment
  if (ggplot2::is_ggplot(alignment)) {
    if (!ggchord_character_plot(alignment))
      ggchord_stop(caller, ": supply a coord_grid() plot or a registered character plot")
    built <- ggplot_build(alignment)
    data <- built$plot$ggchord_alignment
    ggchord_alignment_layout(built, data)
  }
  required <- c("row_id", "column", "seq_id", "pos", "is_gap")
  if (!all(required %in% names(data)) && all(ggchord_alignment_columns %in% names(data)))
    data <- ggchord_alignment_cells(data, caller)
  ggchord_require_columns(data, required, caller)
  keys <- if (from == "source") c("seq_id", "pos") else c("row_id", "column")
  ggchord_require_columns(positions, keys, caller)
  coords <- positions[[keys[2L]]]
  if (!is.numeric(coords) || any(!is.na(coords) &
      (!is.finite(coords) | coords < 1 | coords != floor(coords) | coords > 2^53 - 1)))
    ggchord_stop(caller, ": positions must be positive exact integers or NA")
  if (!is.null(instance)) {
    if (!is.character(instance) || length(instance) != 1L || is.na(instance) ||
        !instance %in% data$row_id) ggchord_stop(caller, ": unknown alignment row")
    data <- data[data$row_id == instance, , drop = FALSE]
  }
  row_group <- match(data$row_id, unique(data$row_id))
  columns_by_row <- split(data$column, row_group)
  if (any(vapply(columns_by_row, anyDuplicated, integer(1L)) > 0L))
    ggchord_stop(caller, ": select a single alignment block")
  fields <- intersect(c(required, "alignment_id", "strand", "domain_type", "letter", "alphabet",
    "source_scope", "source_verified", "alignment_row", "locus_id", "local_position"), names(data))
  # Match the requested coordinates together for each accession. Several
  # alignment rows can report the same source position, in source-table order.
  query_ids <- positions[[keys[1L]]]
  ids <- unique(query_ids)
  cell_positions <- data[[keys[2L]]]
  matches <- vector("list", length(coords))
  for (j in seq_along(ids)) {
    query <- which(query_ids == ids[j])
    if (!length(query)) next
    rows <- which(data[[keys[1L]]] == ids[j] & !is.na(cell_positions))
    requested <- unique(coords[query])
    groups <- factor(match(cell_positions[rows], requested), levels = seq_along(requested))
    hits <- split(rows, groups)
    matches[query] <- hits[match(coords[query], requested)]
  }
  n_pos <- nrow(positions)
  if (!n_pos) {
    empty <- data[FALSE, fields, drop = FALSE]
    empty$status <- empty$reason <- character()
    empty$input_row <- integer()
    return(empty)
  }
  lens <- lengths(matches)
  counts <- ifelse(lens > 0L, lens, 1L)
  input_row <- rep.int(seq_len(n_pos), counts)
  hit_idx <- unlist(lapply(matches, function(at) if (length(at)) at else NA_integer_), use.names = FALSE)
  res <- data[hit_idx, fields, drop = FALSE]
  miss <- is.na(hit_idx)
  if (any(miss)) {
    for (field in keys) {
      col <- res[[field]]
      col[miss] <- positions[[field]][input_row[miss]]
      res[[field]] <- col
    }
  }
  gap <- !miss & (to == "source" & res$is_gap)
  res$status <- ifelse(miss | gap, "unavailable", "available")
  res$reason <- ifelse(miss, "not_present", ifelse(gap, "gap", NA_character_))
  res$input_row <- input_row
  rownames(res) <- NULL
  res
}
