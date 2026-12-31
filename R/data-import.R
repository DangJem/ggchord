# data-import.R - lightweight import helpers for common bioinformatics formats
#
# v0.8.0: read_blast(), read_gff3() and read_fasta_lengths() turn common file
# formats into the tidy data frames ggchord() expects, with no tidyverse
# dependency.  External command-line preparation (BLAST, seqkit, ...) stays
# outside the package; these helpers cover the "read the file in R" step.

# Resolve `file` and `files` into a character vector of paths. `files` may
# contain wildcard patterns (e.g. "examples/fasta/*.fna") and/or literal paths.
ggchord_resolve_files <- function(file, files, fun) {
  for (name in c("file", "files")) {
    value <- get(name)
    if (!is.null(value) && (!is.character(value) || anyNA(value) || any(!nzchar(value))))
      ggchord_stop(fun, "(): `", name, "` must contain non-missing, nonempty character paths")
  }
  paths <- c(file, files)
  if (!length(paths)) ggchord_stop(fun, "(): provide `file` or `files`")

  expanded <- unlist(lapply(paths, function(x) {
    if (file.exists(x) && !dir.exists(x)) {
      # A literal existing file takes precedence over wildcard characters.
      x
    } else if (grepl("[*?[]", x)) {
      g <- Sys.glob(x)
      if (length(g) == 0) {
        ggchord_stop(sprintf("%s(): no files match pattern: %s", fun, x),
             call. = FALSE)
      }
      g
    } else {
      ggchord_stop(sprintf("%s(): file not found: %s", fun, x),
           call. = FALSE)
    }
  }), use.names = FALSE)

  if (any(dir.exists(expanded))) ggchord_stop(fun, "(): expected files, not directories")
  if (length(expanded) == 0) {
    ggchord_stop(sprintf("%s(): no files to read", fun), call. = FALSE)
  }
  expanded[!duplicated(normalizePath(expanded, mustWork = TRUE))]
}

ggchord_check_no_nul <- function(file, caller) {
  con <- file(file, open = "rb")
  first <- readBin(con, what = "raw", n = 65536L)
  close(con)
  if (!length(first)) return(invisible(NULL))
  is_gzip <- length(first) >= 2L && first[1L] == as.raw(0x1f) && first[2L] == as.raw(0x8b)
  stream <- if (is_gzip) gzfile(file, open = "rb") else file(file, open = "rb")
  on.exit(close(stream), add = TRUE)
  line <- 1L
  prev_cr <- FALSE
  repeat {
    buf <- readBin(stream, what = "raw", n = 65536L)
    if (!length(buf)) break
    pos <- which(buf == as.raw(0x00))
    prefix <- if (length(pos)) buf[seq_len(pos[1L] - 1L)] else buf
    # Count LF, CRLF (once), and bare CR (once), including CR split across chunks.
    is_lf <- prefix == as.raw(0x0a)
    is_cr <- prefix == as.raw(0x0d)
    if (length(prefix)) {
      cr_before <- c(prev_cr, if (length(prefix) > 1L) is_cr[-length(prefix)] else logical())
      line <- line + sum(is_cr) + sum(is_lf & !cr_before)
      prev_cr <- is_cr[length(prefix)]
    }
    if (length(pos)) {
      ggchord_stop(caller, ": embedded NUL byte in ", file, " at line ", line)
    }
  }
  invisible(NULL)
}

# All text readers use UTF-8; reject invalid bytes instead of rewriting IDs.
ggchord_read_text <- function(file, caller) {
  ggchord_check_no_nul(file, caller)
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  ggchord_check_text_lines(lines, file, caller, 0)
}

ggchord_check_text_lines <- function(lines, file, caller, offset) {
  invalid <- which(is.na(iconv(lines, from = "UTF-8", to = "UTF-8", sub = NA)))
  if (length(invalid)) ggchord_stop(caller, ": invalid UTF-8 in ", file,
    " at line ", offset + invalid[1L], "; convert the file to UTF-8 explicitly")
  if (!offset && length(lines)) lines[1L] <- sub("^\ufeff", "", lines[1L])
  lines
}

# Translate labels emitted by BLAST outfmt 7's `# Fields:` header to the
# conventional ggchord/BLAST column names. Unknown fields are retained using a
# stable snake-case name rather than being discarded.
ggchord_blast_field_names <- function(file, lines = NULL) {
  if (is.null(lines)) lines <- ggchord_read_text(file, "read_blast()")
  headers <- grep("^# Fields:", lines, value = TRUE)
  if (length(headers) == 0) return(NULL)
  parsed <- lapply(headers, function(x) {
    trimws(strsplit(sub("^# Fields:\\s*", "", x), ",", fixed = TRUE)[[1]])
  })
  signatures <- vapply(parsed, paste, collapse = "\r", character(1))
  if (length(unique(signatures)) != 1) {
    ggchord_stop("read_blast(): inconsistent '# Fields:' headers in ", file)
  }
  fields <- tolower(parsed[[1]])
  lookup <- c(
    "query id" = "qaccver", "query acc." = "qaccver",
    "query acc.ver" = "qaccver", "subject id" = "saccver",
    "subject acc." = "saccver", "subject acc.ver" = "saccver",
    "% identity" = "pident", "alignment length" = "length",
    "mismatches" = "mismatch", "gap opens" = "gapopen",
    "q. start" = "qstart", "q. end" = "qend",
    "s. start" = "sstart", "s. end" = "send",
    "evalue" = "evalue", "bit score" = "bitscore",
    "% positives" = "ppos", "query coverage per subject" = "qcovs",
    "query length" = "qlen", "subject length" = "slen",
    "subject strand" = "sstrand", "subject title" = "stitle"
  )
  out <- unname(lookup[fields])
  unknown <- is.na(out)
  out[unknown] <- gsub("(^_+|_+$)", "",
                       gsub("[^a-z0-9]+", "_", fields[unknown]))
  make.unique(out, sep = "_")
}

ggchord_add_source_file <- function(data, file, keep_source_file) {
  if (!is.logical(keep_source_file) || length(keep_source_file) != 1 || is.na(keep_source_file)) {
    ggchord_stop("keep_source_file must be TRUE or FALSE")
  }
  if (isTRUE(keep_source_file)) data$.source_file <- rep(as.character(file), nrow(data))
  data
}


# Internal single-file reader; the public read_blast() wrapper resolves
# `file` / `files` and combines the result.
read_blast_single <- function(file, format = c("auto", "outfmt6", "outfmt7", "custom"),
                               col_names = NULL, comment = "#", ...) {
  format <- ggchord_match_arg(format)
  if (is.character(file) && length(file) == 1 && !file.exists(file)) {
    ggchord_stop("read_blast(): file not found: ", file, call. = FALSE)
  }

  lines <- ggchord_read_text(file, "read_blast()")
  header_names <- ggchord_blast_field_names(file, lines)
  dots <- list(...)
  if (!is.character(comment) || length(comment) != 1L || is.na(comment) || nchar(comment) > 1L)
    ggchord_stop("read_blast(): comment must be one character or an empty string")
  content <- lines
  if (nzchar(comment)) {
    is_comment <- startsWith(trimws(lines, which = "left"), comment)
    content[is_comment] <- ""
  }
  source_line <- which(nzchar(trimws(content)))
  if (!is.null(dots$skip)) source_line <- source_line[source_line > dots$skip]
  if (!is.null(dots$nrows) && dots$nrows >= 0) source_line <- head(source_line, dots$nrows)
  std12 <- c("qaccver", "saccver", "pident", "length", "mismatch", "gapopen",
             "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  ext17 <- c(std12, "qcovs", "qlen", "slen", "sstrand", "stitle")
  empty <- !length(source_line)
  if (empty) {
    zero_hits <- any(grepl("^#\\s*0 hits found\\s*$", lines, perl = TRUE))
    fields <- col_names %||% header_names
    if (is.null(fields) && (format == "outfmt6" || (format != "custom" && zero_hits)))
      fields <- std12
    if (is.null(fields)) ggchord_stop("read_blast(): no data rows or declared fields in ", file)
    widths <- length(fields)
    col_names <- fields
  } else {
    widths <- lengths(strsplit(paste0(content[source_line], "\t"), "\t", fixed = TRUE))
    if (length(unique(widths)) != 1L) ggchord_stop(
      "read_blast(): inconsistent field counts in ", file, " at source lines ",
      paste(source_line[widths != widths[1L]], collapse = ", "))
  }
  classes <- dots$colClasses %||% "character"
  if (!is.null(names(classes))) {
    fields <- col_names %||% header_names %||% switch(as.character(widths[1L]),
      "12" = std12, "17" = ext17)
    index <- match(names(classes), fields)
    unspecified <- is.na(index)
    table_names <- dots$col.names %||% paste0("V", seq_len(widths[1L]))
    index[unspecified] <- match(names(classes)[unspecified], table_names)
    if (anyNA(index) || anyDuplicated(index))
      ggchord_stop("read_blast(): named colClasses must identify distinct input fields")
    selected <- classes
    classes <- rep("character", widths[1L])
    classes[index] <- unname(selected)
  }
  dots$colClasses <- NULL
  missing_values <- dots$na.strings %||% character()
  dots$na.strings <- NULL
  raw <- if (empty) as.data.frame(matrix(character(), 0L, widths)) else
    do.call(utils::read.table, c(list(
    text = paste(content[source_line], collapse = "\n"), sep = "\t", header = FALSE, quote = "",
    comment.char = "", fill = FALSE,
    stringsAsFactors = FALSE, colClasses = classes, na.strings = missing_values), dots))
  if (ncol(raw) == 0 || (!empty && nrow(raw) == 0)) {
    ggchord_stop("read_blast(): no data rows parsed from ", file, call. = FALSE)
  }

  if (is.null(col_names)) {
    col_names <- if (format == "custom") {
      ggchord_stop("read_blast(): col_names is required when format = 'custom'",
           call. = FALSE)
    } else if (format == "outfmt7") {
      if (is.null(header_names)) {
        ggchord_stop("read_blast(): format = 'outfmt7' requires a '# Fields:' header")
      }
      header_names
    } else if (format == "outfmt6") {
      if (ncol(raw) != 12) {
        ggchord_stop("read_blast(): format = 'outfmt6' requires the standard 12 columns; use format = 'custom' with col_names for another layout")
      }
      std12
    } else if (!is.null(header_names)) {
      header_names
    } else if (ncol(raw) == 12) {
      std12
    } else if (ncol(raw) == 17) {
      ext17
    } else {
      ggchord_stop(sprintf(paste0(
        "read_blast(): cannot auto-detect the column layout (%d columns found). ",
        "Expected 12 (outfmt 6) or 17 (outfmt 7 with qcovs/qlen/slen/sstrand/stitle). ",
        "Pass col_names and format = 'custom' for other layouts."),
        ncol(raw)), call. = FALSE)
    }
  } else {
    if (length(col_names) != ncol(raw)) {
      ggchord_stop(sprintf("read_blast(): col_names has %d entries but the file has %d columns",
                   length(col_names), ncol(raw)), call. = FALSE)
      }
  }
  if (length(col_names) != ncol(raw)) {
    ggchord_stop(sprintf(
      "read_blast(): the declared field list has %d entries but data rows have %d columns",
      length(col_names), ncol(raw)))
  }
  if (!is.character(col_names) || anyNA(col_names) || any(!nzchar(col_names)) ||
      anyDuplicated(col_names))
    ggchord_stop("read_blast(): col_names must be unique nonempty names")
  reserved <- intersect(col_names, c(".source_line", ".source_row", ".source_file",
    ".source_input", ".source_token"))
  if (length(reserved)) ggchord_stop("read_blast(): columns reserved for file provenance: ",
    paste(reserved, collapse = ", "))
  # The input vocabulary here is BLAST's own (-outfmt) field grammar.
  # Translate once at the format boundary, never in a plotting layer.
  roles <- c(qseqid = "seq_id", qaccver = "seq_id", qacc = "seq_id",
    sseqid = "seq_id2", saccver = "seq_id2", sacc = "seq_id2",
    qstart = "start", qend = "end", sstart = "start2", send = "end2",
    qstrand = "strand", sstrand = "strand2", qlen = "ref_length",
    slen = "ref_length2", pident = "identity_pct", length = "alignment_length")
  at <- match(col_names, names(roles)); known <- !is.na(at)
  col_names[known] <- unname(roles[at[known]])
  if (anyDuplicated(col_names)) ggchord_stop("read_blast(): multiple input fields map to the same Link role")
  names(raw) <- col_names
  raw$.source_line <- source_line[seq_len(nrow(raw))]

  req <- ggchord_ribbon_required_columns()
  missing <- setdiff(req, col_names)
  if (length(missing) > 0) {
    ggchord_stop("read_blast(): required ribbon_data column(s) missing: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  num_cols <- intersect(c("identity_pct", "alignment_length", "mismatch", "gapopen",
                          "start", "end", "start2", "end2",
                          "evalue", "bitscore", "ppos", "qcovs", "qcovhsp", "ref_length", "ref_length2",
                          "score", "nident", "positive", "gaps", "qframe", "sframe"),
                        col_names)
  for (nm in num_cols) {
    if (!is.numeric(raw[[nm]])) {
      value <- if (is.factor(raw[[nm]])) as.character(raw[[nm]]) else raw[[nm]]
      converted <- suppressWarnings(as.numeric(value))
      if (any(is.na(converted) & !is.na(raw[[nm]]))) {
        warning(sprintf("read_blast(): column '%s' contains non-numeric values that were coerced to NA",
                        nm), call. = FALSE)
      }
      raw[[nm]] <- converted
    }
  }
  ggchord_conversion_ids(raw$seq_id, "read_blast()")
  ggchord_conversion_ids(raw$seq_id2, "read_blast()")
  ggchord_conversion_coordinates(raw, c("start", "end", "start2", "end2",
    intersect(c("alignment_length", "ref_length", "ref_length2"), names(raw))), "read_blast()")
  if ("ref_length" %in% names(raw)) {
    bad_q <- !is.na(raw$ref_length) & (raw$start > raw$ref_length | raw$end > raw$ref_length)
    if (any(bad_q))
      ggchord_stop("read_blast(): query coordinates exceed declared qlen/ref_length at row ",
        which(bad_q)[1L])
  }
  if ("ref_length2" %in% names(raw)) {
    bad_s <- !is.na(raw$ref_length2) & (raw$start2 > raw$ref_length2 | raw$end2 > raw$ref_length2)
    if (any(bad_s))
      ggchord_stop("read_blast(): subject coordinates exceed declared slen/ref_length2 at row ",
        which(bad_s)[1L])
  }
  identity <- raw[["identity_pct"]]
  if (any(!is.finite(identity) | identity < 0 | identity > 100))
    ggchord_stop("read_blast(): identity_pct must be a finite percentage in [0, 100]")

  extra <- setdiff(names(raw), req)
  raw[, c(req, extra), drop = FALSE]
}

#' Read a BLAST tabular result
#'
#' Read standard 12-column outfmt 6, outfmt 7 with declared fields or a
#' custom table. Retain the original alignment column count and source
#' identity, and preserve direction separately from ordered endpoints.
#' Standard BLAST output does not declare complete reference lengths.
#' Files reporting zero hits return a typed empty table.
#'
#' @param file Local BLAST table paths.
#' @param format `"auto"`, `"outfmt6"`, `"outfmt7"`, or `"custom"`.
#' @param col_names Explicit input column names for custom tables.
#' @param comment Comment prefix. Supply an empty string to disable comments.
#' @param keep_source_file Whether to include row-level source paths.
#' @return An interval relationship table with file and row provenance.
#' @export
#' @examples
#' f <- tempfile(fileext = ".tsv")
#' line <- paste(
#'   "A", "B", 98, 141, 2, 0, 100, 240, 150, 290, "1e-20", 100,
#'   sep = "\t"
#' )
#' writeLines(line, f)
#' blast <- read_blast(f, format = "outfmt6")
#' unlink(f)
read_blast <- function(file, format = "auto", col_names = NULL,
                       comment = "#", keep_source_file = FALSE) {

  format <- ggchord_match_arg(format, c("auto", "outfmt6", "outfmt7", "custom"))
  paths <- ggchord_resolve_files(file, NULL, "read_blast")
  out <- lapply(paths, function(f) {
    data <- read_blast_single(f, format = format, col_names = col_names,
                              comment = comment)
    if (all(ggchord_ribbon_required_columns() %in% names(data))) {
      for (field in intersect(c("strand", "strand2"), names(data))) {
        original <- as.character(data[[field]])
        text <- tolower(trimws(original))
        named <- text %in% c("plus", "minus")
        if (!any(named)) next
        data[[paste0("source_", field)]] <- original
        data[[field]][named] <- unname(c(plus = "+", minus = "-")[text[named]])
      }
      data <- ggchord_order_link_endpoints(data, "read_blast()", directional_order = TRUE)
    }
    ggchord_add_source_file(data, f, keep_source_file)
  })
  out_df <- ggchord_format_import(ggchord_rbind_fill(out), paths, "BLAST",
    vapply(out, nrow, integer(1)), "1-based-inclusive")
  ggchord_mark_table(out_df, "interval_link")
}

# Internal single-file reader; the public read_gff3() wrapper resolves
# `file` / `files` and combines the result.
read_gff3_single <- function(file, feature_types = "CDS",
                              anno_from = c("product", "Name", "gene", "ID"),
                              unstranded = c("plus", "drop", "keep")) {
  unstranded <- ggchord_match_arg(unstranded)
  if (!is.null(feature_types) && (!is.character(feature_types) || !length(feature_types) || anyNA(feature_types))) {
    ggchord_stop("read_gff3(): feature_types must be a non-empty character vector",
         call. = FALSE)
  }
  if (is.character(file) && length(file) == 1 && !file.exists(file)) {
    ggchord_stop("read_gff3(): file not found: ", file, call. = FALSE)
  }

  lines <- ggchord_read_text(file, "read_gff3()")
  fasta <- which(lines == "##FASTA")
  if (length(fasta) > 0) {
    lines <- if (fasta[1] > 1) lines[seq_len(fasta[1] - 1L)] else character(0)
  }
  source_line <- which(nzchar(trimws(lines)) & !grepl("^#", lines))
  data_lines <- lines[source_line]
  if (length(data_lines) == 0) {
    ggchord_stop("read_gff3(): no feature rows found in ", file)
  }
  if (any(lengths(strsplit(paste0(data_lines, "\t__end__"), "\t", fixed = TRUE)) != 10L))
    ggchord_stop("read_gff3(): expected exactly 9 tab-separated fields in ", file)
  raw <- utils::read.table(text = paste(data_lines, collapse = "\n"),
                           sep = "\t", header = FALSE, quote = "",
                           comment.char = "", fill = TRUE,
                           stringsAsFactors = FALSE, colClasses = "character",
                           na.strings = character())
  raw$.source_line <- source_line
  if (ncol(raw) < 9) {
    ggchord_stop(sprintf("read_gff3(): expected 9 GFF3 columns but found %d in %s",
                 ncol(raw), file), call. = FALSE)
  }
  names(raw)[1:9] <- c("seqid", "source", "type", "start", "end",
                       "score", "strand", "phase", "attributes")

  raw$start <- suppressWarnings(as.numeric(raw$start))
  raw$end <- suppressWarnings(as.numeric(raw$end))
  for (column in c("score", "phase")) raw[[column]] <- utils::type.convert(
    raw[[column]], as.is = TRUE, na.strings = character())
  invalid <- !is.finite(raw$start) | !is.finite(raw$end) |
    raw$start < 1 | raw$start > raw$end | raw$end > 2^53 - 1 |
    raw$start != floor(raw$start) | raw$end != floor(raw$end)
  if (any(invalid))
    ggchord_stop("read_gff3(): invalid one-based closed interval in ", file,
      " at line ", raw$.source_line[which(invalid)[1L]])
  invalid <- !raw$strand %in% c("+", "-", ".", "?")
  if (any(invalid))
    ggchord_stop("read_gff3(): invalid strand in ", file,
      " at line ", raw$.source_line[which(invalid)[1L]])

  sub <- if (is.null(feature_types)) raw else raw[raw$type %in% feature_types, , drop = FALSE]
  if (nrow(sub) == 0) {
    ggchord_stop(sprintf(paste0("read_gff3(): no features of type(s) %s found in %s; ",
                        "use feature_types to select the features to keep"),
                 paste(feature_types, collapse = ", "), file), call. = FALSE)
  }

  source_strand <- sub$strand
  if (unstranded == "plus") {
    unknown <- !sub$strand %in% c("+", "-")
    if (any(unknown)) message("read_gff3(): ", sum(unknown),
      " selected row(s) with unknown strand displayed as + in ", basename(file),
      "; source_strand retains the input. Use unstranded = 'keep' to retain unknown strands.")
    sub$strand[unknown] <- "+"
  } else if (unstranded == "drop") {
    keep <- sub$strand %in% c("+", "-")
    sub <- sub[keep, , drop = FALSE]
    source_strand <- source_strand[keep]
  } else {
    sub$strand[!sub$strand %in% c("+", "-")] <- "."
  }
  if (nrow(sub) == 0) {
    ggchord_stop("read_gff3(): no features with a '+' or '-' strand remain after filtering",
         call. = FALSE)
  }

  attribute_parts <- strsplit(sub$attributes, ";", fixed = TRUE)
  anno <- vapply(attribute_parts, extract_gff3_attr, character(1),
    keys = anno_from, USE.NAMES = FALSE)

  out <- data.frame(
    seq_id = sub$seqid,
    start = sub$start,
    end = sub$end,
    strand = sub$strand,
    anno = anno,
    type = sub$type,
    source = sub$source,
    score = sub$score,
    phase = sub$phase,
    attributes = sub$attributes,
    .source_line = sub$.source_line,
    stringsAsFactors = FALSE
  )
  out$source_strand <- source_strand
  out$feature_id <- vapply(attribute_parts, extract_gff3_attr, character(1), keys = "ID")
  transl_table <- vapply(attribute_parts, extract_gff3_attr, character(1), keys = "transl_table")
  if (any(!is.na(transl_table))) {
    tc <- suppressWarnings(as.numeric(transl_table))
    if (any(!is.na(transl_table) & (!is.finite(tc) | tc < 1 | tc != floor(tc))))
      ggchord_stop("read_gff3(): invalid transl_table value in ", file)
    out$genetic_code <- tc
  }
  transl_except <- vapply(attribute_parts, extract_gff3_attr, character(1), keys = "transl_except")
  if (any(!is.na(transl_except))) out$transl_except <- transl_except
  slippage <- vapply(attribute_parts, extract_gff3_attr, character(1), keys = "ribosomal_slippage")
  if (any(!is.na(slippage))) out$ribosomal_slippage <- slippage
  # Split before decoding: an escaped comma is part of one identifier.
  out$parent_ids <- I(lapply(attribute_parts, function(parts) {
    hit <- parts[startsWith(parts, "Parent=")]
    if (!length(hit) || !nzchar(substring(hit[1L], 8L))) return(character())
    vapply(strsplit(substring(hit[1L], 8L), ",", fixed = TRUE)[[1]],
      gff3_percent_decode, character(1), USE.NAMES = FALSE)
  }))
  declaration <- grep("^##", lines, value = TRUE)
  region_lines <- grep("^##sequence-region[[:space:]]+", declaration, value = TRUE)
  if (length(region_lines)) {
    reg_parts <- strsplit(trimws(region_lines), "[[:space:]]+")
    reg_ok <- vapply(reg_parts, length, integer(1)) >= 4L
    if (any(reg_ok)) {
      reg_ids <- vapply(reg_parts[reg_ok], `[`, character(1), 2L)
      reg_ends <- suppressWarnings(as.numeric(vapply(reg_parts[reg_ok], `[`, character(1), 4L)))
      at <- match(out$seq_id, reg_ids)
      over <- !is.na(at) & is.finite(reg_ends[at]) & out$end > reg_ends[at]
      if (any(over)) {
        first_bad <- which(over)[1L]
        is_circ <- grepl("(^|;)Is_circular=true(;|$)", sub$attributes[first_bad], ignore.case = TRUE)
        if (is_circ) {
          ggchord_stop("read_gff3(): origin-spanning circular interval (",
            out$start[first_bad], "..", out$end[first_bad], " > ", reg_ends[at[first_bad]],
            ") in ", file, " at line ", out$.source_line[first_bad],
            "; split into ordered 1-based segments before import")
        }
        ggchord_stop("read_gff3(): interval exceeds ##sequence-region length in ",
          file, " at line ", out$.source_line[first_bad])
      }
    }
  }
  attr(out, "source_declarations") <- declaration
  attr(out, "source_records") <- setNames(data_lines, source_line)
  out
}

#' Read GFF3 annotations
#'
#' Retain unknown strand and phase. Repeated IDs may represent separate
#' parts of one biological feature. Parent IDs are decoded as lists and
#' the original file declarations and source records are reported.
#'
#' @param file Local GFF3 paths.
#' @param feature_types Optional set of feature types. NULL keeps all.
#' @param label_from Ordered attributes used to derive the label.
#' @param unstranded `"keep"` retains unknown strands. `"drop"` removes
#'   those rows.
#' @param keep_source_file Whether to include row-level source paths.
#' @return A feature table with ordered source intervals, attributes,
#'   labels, parent IDs, strand, phase and a file report.
#' @export
#' @examples
#' f <- tempfile(fileext=".gff3")
#' writeLines(c("##gff-version 3",
#'  "A	source	CDS	100	240	.	+	0	ID=g1;Name=example"), f)
#' ann <- read_gff3(f, feature_types="CDS")
#' unlink(f)
read_gff3 <- function(file, feature_types = NULL,
                      label_from = c("product", "Name", "gene", "ID"),
                      unstranded = "keep", keep_source_file = FALSE) {

  unstranded <- ggchord_match_arg(unstranded, c("keep", "drop"))
  paths <- ggchord_resolve_files(file, NULL, "read_gff3")
  out <- lapply(seq_along(paths), function(i) {
    f <- paths[i]
    data <- read_gff3_single(f, feature_types = feature_types,
                             anno_from = label_from, unstranded = unstranded)
    data$label <- data$anno
    data$.source_input <- rep(i, nrow(data))
    ggchord_add_source_file(data, f, keep_source_file)
  })
  result <- ggchord_format_import(ggchord_rbind_fill(out), paths, "GFF3",
    vapply(out, nrow, integer(1)), "1-based-inclusive")
  attr(result, "ggchord_import")$annotation_files <- normalizePath(paths)
  attr(result, "ggchord_import")$declarations <- setNames(lapply(out, attr, "source_declarations"), paths)
  if (keep_source_file)
    attr(result, "ggchord_import")$source_records <- setNames(lapply(out, attr, "source_records"), paths)
  ggchord_mark_table(result, "feature")
}

#' Extract a GFF3 attribute value by key
#' @noRd
extract_gff3_attr <- function(parts, keys) {
  if (!length(parts) || is.na(parts[1L])) return(NA_character_)
  for (k in keys) {
    prefix <- paste0(k, "=")
    hit <- parts[startsWith(parts, prefix)]
    if (length(hit) > 0) {
      v <- substring(hit[1], nchar(prefix) + 1L)
      if (nzchar(v)) return(gff3_percent_decode(v))
    }
  }
  NA_character_
}

#' Decode GFF3 percent-encoding (\%XX) without touching literal '+'
#' @noRd
gff3_percent_decode <- function(x) {
  if (!grepl("%", x, fixed = TRUE)) return(x)
  vapply(x, function(s) {
    utils::URLdecode(gsub("%(?![0-9A-Fa-f]{2})", "%25", s, perl = TRUE))
  }, character(1), USE.NAMES = FALSE)
}

# Internal single-file reader; the public read_fasta_lengths() wrapper
# resolves `file` / `files` and combines the result.
read_fasta_lengths_single <- function(file, header_delim = NULL, keep_sequence = FALSE,
                                      allow_gaps = FALSE, alphabet = NULL) {
  if (is.character(file) && length(file) == 1 && !file.exists(file)) {
    ggchord_stop("read_fasta_lengths(): file not found: ", file, call. = FALSE)
  }
  ggchord_check_no_nul(file, "read_fasta_lengths()")
  bad_pattern <- if (!is.null(alphabet)) {
    paste0("[^", paste0(ggchord_alphabet_letters(alphabet), collapse = ""), "]")
  } else NULL
  connection <- file(file, open = "rt")
  on.exit(close(connection), add = TRUE)
  chunks <- list()
  record <- 0L
  offset <- 0
  repeat {
    lines <- readLines(connection, n = 8192L, warn = FALSE, encoding = "UTF-8")
    if (!length(lines)) break
    lines <- ggchord_check_text_lines(lines, file, "read_fasta_lengths()", offset)
    header <- startsWith(lines, ">")
    index <- record + cumsum(header)
    if (any(index == 0L & nzchar(trimws(lines))))
      ggchord_stop("read_fasta_lengths(): sequence text before the first FASTA header in ", file)
    ids <- trimws(substring(lines[header], 2L))
    parts <- if (is.null(header_delim)) strsplit(ids, "[[:space:]]+") else
      strsplit(ids, header_delim, fixed = TRUE)
    ids <- vapply(parts, `[`, character(1), 1L)
    if (anyNA(ids) || any(!nzchar(ids))) ggchord_stop("read_fasta_lengths(): empty sequence identifier in ", file)
    rows <- which(!header & index > 0L)
    symbols <- gsub("[[:space:]]+", "", lines[rows])
    if (!allow_gaps && any(grepl("[-.]", symbols)))
      ggchord_stop("read_fasta_lengths(): use read_aligned_fasta() for gapped input: ", file)
    if (!is.null(bad_pattern) && length(symbols) && any(grepl(bad_pattern, toupper(symbols)))) {
      ggchord_stop("read_fasta_lengths(): invalid character(s) for alphabet = '", alphabet,
        "' in ", file)
    }
    runs <- split(symbols, factor(index[rows], levels = unique(index[rows])))
    chunks[[length(chunks) + 1L]] <- list(ids = ids, title = substring(lines[header], 2L),
      line = offset + which(header),
      index = unique(index[rows]), length = vapply(runs, function(x) sum(as.double(nchar(x))), numeric(1)),
      sequence = if (keep_sequence) vapply(runs, paste0, collapse = "", FUN.VALUE = character(1)))
    record <- tail(index, 1L)
    offset <- offset + length(lines)
  }
  if (!record) ggchord_stop("read_fasta_lengths(): no FASTA headers in ", file)
  collect <- function(name) unlist(lapply(chunks, `[[`, name), use.names = FALSE)
  index <- collect("index")
  lens <- numeric(record)
  if (length(index)) lens[unique(index)] <- rowsum(collect("length"), index, reorder = FALSE)[, 1L]
  out <- data.frame(seq_id = collect("ids"), length = lens, source_title = collect("title"),
    .source_line = collect("line"))
  if (keep_sequence) {
    sequence <- character(record)
    if (length(index)) sequence[unique(index)] <- vapply(
      split(collect("sequence"), factor(index, levels = unique(index))), paste0, collapse = "", FUN.VALUE = character(1))
    out$sequence <- sequence
  }
  out
}

#' Read complete sequence lengths from FASTA
#'
#' Count both uppercase and lowercase source characters, excluding wrapping
#' whitespace. Gaps belong in [read_aligned_fasta()]. A FASTA record's full
#' length does not prove that it is the full chromosome from which the
#' record originated.
#'
#' @param file Local FASTA paths.
#' @param alphabet Optional symbol alphabet (`"DNA"`, `"RNA"`, or `"AA"`).
#'   When supplied, validates sequence characters against that alphabet while
#'   reading and records it in the returned reference table.
#' @param header_delim Optional literal identifier separator. The default
#'   uses the first whitespace-separated token.
#' @param keep_sequence Include original ungapped characters.
#' @param keep_source_file Whether to include row-level source paths.
#' @return A reference data frame with `seq_id`, `length`, `domain_type = "cell"`,
#'   optional `alphabet` and `sequence`. Headers and file provenance are retained.
#' @export
#' @examples
#' f <- tempfile(fileext=".fa")
#' writeLines(c(">A", "ACGTACGT"), f)
#' ref <- read_fasta_lengths(f, alphabet = "DNA", keep_sequence = TRUE)
#' unlink(f)
read_fasta_lengths <- function(file, alphabet = NULL, header_delim = NULL,
                               keep_sequence = FALSE, keep_source_file = FALSE) {

  if (!is.logical(keep_sequence) || length(keep_sequence) != 1L || is.na(keep_sequence))
    ggchord_stop("read_fasta_lengths(): keep_sequence must be TRUE or FALSE")
  if (!is.null(alphabet))
    alphabet <- ggchord_match_arg(alphabet, c("DNA", "RNA", "AA"))

  paths <- ggchord_resolve_files(file, NULL, "read_fasta_lengths")
  out <- lapply(paths, function(f) {
    data <- read_fasta_lengths_single(f, header_delim = header_delim,
      keep_sequence = keep_sequence, alphabet = alphabet)
    data$domain_type <- rep("cell", nrow(data))
    if (!is.null(alphabet)) data$alphabet <- rep(alphabet, nrow(data))
    ggchord_add_source_file(data, f, keep_source_file)
  })
  res <- ggchord_rbind_fill(out)
  if (anyDuplicated(res$seq_id)) ggchord_stop("read_fasta_lengths(): duplicate reference IDs")
  if (any(res$length < 1)) ggchord_stop("read_fasta_lengths(): empty records are not complete references")
  out_df <- ggchord_format_import(res, paths, "FASTA", vapply(out, nrow, integer(1)),
    "sequence-lengths")
  ggchord_mark_table(out_df, "reference")
}
