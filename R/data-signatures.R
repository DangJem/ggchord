# Existing protein annotations only: no domain caller or online lookup.
# https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html
# https://pfam-docs.readthedocs.io/en/latest/api.html

ggchord_signature_integer <- function(value, name, caller) {
  if (length(value) != 1L || !(is.numeric(value) || is.character(value)))
    ggchord_stop(caller, ': ', name, ' must be one positive source coordinate/length')
  number <- suppressWarnings(as.numeric(value))
  if (!is.finite(number) || number < 1 || number != floor(number) || number > 2^53-1)
    ggchord_stop(caller, ': ', name, ' must be an exact positive integer')
  number
}

ggchord_signature_text <- function(value, name, caller, optional = FALSE) {
  if (optional && is.null(value)) return(NA_character_)
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value))
    ggchord_stop(caller, ': missing/noncharacter ', name)
  value
}

ggchord_signature_row <- function(id, length, start, end, signature, description,
    analysis, type, model, score, fields, match, fragment, caller) {
  id <- ggchord_signature_text(id, 'protein accession', caller)
  signature <- ggchord_signature_text(signature, 'signature accession', caller)
  length <- ggchord_signature_integer(length, 'full protein length', caller)
  start <- ggchord_signature_integer(start, 'start', caller)
  end <- ggchord_signature_integer(end, 'end', caller)
  if (end < start || end > length) ggchord_stop(caller, ': signature interval exceeds its declared protein length')
  out <- data.frame(seq_id = id, start = start, end = end, strand = '.', directionality = 'none',
    feature_id = NA_character_, anno = signature, type = type,
    signature_id = signature, signature_description = description,
    analysis = analysis, model_id = model, source_length = length,
    .source_match = match, .source_fragment = fragment, stringsAsFactors = FALSE)
  # Scores are opaque native evidence. Neither strings nor JSON numbers imply
  # a shared metric, and repeated model IDs are not unique feature instances.
  out$source_score <- I(list(score))
  out$source_fields <- I(list(fields))
  out
}

ggchord_signature_tsv <- function(text, caller) {
  index <- which(nzchar(trimws(text)) & !grepl('^[[:space:]]*#', text))
  n <- length(index)
  if (!n) return(list(rows = list(), sequences = list(), parsed = list(), pagination = NULL))
  # Retain even empty trailing fields; metadata is not whitespace-delimited.
  raw_fields <- strsplit(paste0(text[index], '\t.'), '\t', fixed = TRUE)
  lens <- lengths(raw_fields) - 1L
  bad <- which(lens < 11L | lens > 15L)
  if (length(bad)) ggchord_stop(caller,
    ': signature TSV needs 11-15 tab-separated fields at line ', index[bad[1L]])
  fields_list <- lapply(seq_len(n), function(i) raw_fields[[i]][seq_len(lens[i])])
  f1 <- vapply(fields_list, `[`, character(1L), 1L)
  f2 <- vapply(fields_list, `[`, character(1L), 2L)
  f3 <- vapply(fields_list, `[`, character(1L), 3L)
  f4 <- vapply(fields_list, `[`, character(1L), 4L)
  f5 <- vapply(fields_list, `[`, character(1L), 5L)
  f6 <- vapply(fields_list, `[`, character(1L), 6L)
  f7 <- vapply(fields_list, `[`, character(1L), 7L)
  f8 <- vapply(fields_list, `[`, character(1L), 8L)
  f9 <- vapply(fields_list, `[`, character(1L), 9L)
  if (anyNA(f1) || any(!nzchar(f1))) ggchord_stop(caller, ': missing/noncharacter protein accession')
  if (anyNA(f5) || any(!nzchar(f5))) ggchord_stop(caller, ': missing/noncharacter signature accession')
  parse_int_vec <- function(v, name) {
    num <- suppressWarnings(as.numeric(v))
    if (any(!is.finite(num) | num < 1 | num != floor(num) | num > 2^53 - 1))
      ggchord_stop(caller, ': ', name, ' must be an exact positive integer')
    num
  }
  len_num <- parse_int_vec(f3, 'full protein length')
  st_num  <- parse_int_vec(f7, 'start')
  en_num  <- parse_int_vec(f8, 'end')
  if (any(en_num < st_num | en_num > len_num))
    ggchord_stop(caller, ': signature interval exceeds its declared protein length')
  desc <- ifelse(nzchar(f6), f6, NA_character_)
  tbl <- list2DF(list(
    seq_id = f1, start = st_num, end = en_num,
    strand = rep('.', n), directionality = rep('none', n),
    feature_id = rep(NA_character_, n), anno = f5,
    type = rep('signature_match', n), signature_id = f5,
    signature_description = desc, analysis = f4,
    model_id = rep(NA_character_, n), source_length = len_num,
    .source_match = seq_len(n), .source_fragment = rep(1L, n),
    source_score = I(as.list(f9)),
    source_fields = I(fields_list),
    source_md5 = f2,
    .source_line = index, .source_record = seq_len(n)
  ))
  seq_tbl <- list2DF(list(seq_id = f1, source_length = len_num, source_md5 = f2))
  list(rows = list(tbl), sequences = list(seq_tbl), parsed = fields_list, pagination = NULL)
}

ggchord_signature_json <- function(parsed, caller) {
  entries <- parsed$results
  if (is.null(entries) && !is.null(parsed$metadata) && !is.null(parsed$proteins)) entries <- list(parsed)
  if (!is.list(entries)) ggchord_stop(caller, ': expected cached entry JSON with results containing metadata and proteins')
  rows <- list(); sequences <- list(); match <- 0L
  for (i in seq_along(entries)) {
    entry <- entries[[i]]; metadata <- entry$metadata
    if (!is.list(entry$proteins)) ggchord_stop(caller, ': entry JSON needs a proteins list')
    signature <- ggchord_signature_text(metadata$accession, 'signature accession', caller)
    description <- metadata$name
    if (is.list(description)) description <- description$name %||% description$short
    description <- ggchord_signature_text(description, 'signature name', caller, optional = TRUE)
    analysis <- ggchord_signature_text(metadata$source_database, 'source database', caller)
    type <- ggchord_signature_text(metadata$type, 'entry type', caller)
    for (j in seq_along(entry$proteins)) {
      protein <- entry$proteins[[j]]
      id <- ggchord_signature_text(protein$accession, 'protein accession', caller)
      length <- ggchord_signature_integer(protein$protein_length, 'full protein length', caller)
      sequences[[length(sequences)+1L]] <- data.frame(seq_id = id, source_length = length,
        source_md5 = NA_character_, stringsAsFactors = FALSE)
      for (k in seq_along(protein$entry_protein_locations)) {
        location <- protein$entry_protein_locations[[k]]
        match <- match+1L
        if (!length(location$fragments)) ggchord_stop(caller, ': source location lacks fragments; cannot infer a footprint')
        pieces <- lapply(seq_along(location$fragments), function(n) {
          fragment <- location$fragments[[n]]
          model <- ggchord_signature_text(location$model, 'model ID', caller, optional = TRUE)
          ggchord_signature_row(id, length, fragment$start, fragment$end,
            signature, description, analysis, type, model, location$score, fragment, match, n, caller)
        })
        out <- pieces[[1L]]
        segments <- do.call(rbind, lapply(seq_along(pieces), function(n) data.frame(
          start = pieces[[n]]$start, end = pieces[[n]]$end, strand = '.',
          segment_index = n, segment_type = 'standard',
          fragment_status = ggchord_signature_text(location$fragments[[n]][['dc-status']],
            'fragment status', caller, optional = TRUE), stringsAsFactors = FALSE)))
        out$start <- min(segments$start); out$end <- max(segments$end)
        out$segments <- I(list(segments))
        out$source_fields <- I(list(location$fragments))
        out$.source_fragment <- NULL
        out$source_md5 <- NA_character_
        out$.source_record <- i; out$.source_protein <- j; out$.source_location <- k
        representative <- if (is.null(location$representative)) NA else location$representative
        if (!is.logical(representative) || length(representative) != 1L)
          ggchord_stop(caller, ': representative must be a source logical flag')
        out$representative <- representative
        rows[[length(rows)+1L]] <- out
      }
    }
  }
  list(rows = rows, sequences = sequences, parsed = parsed,
    pagination = list(count = parsed$count, next_page = parsed[['next']], previous_page = parsed$previous))
}

#' Read existing protein signature matches
#'
#' Keep original protein lengths, match scores, database provenance and
#' discontinuous fragments. Entry JSON pagination URLs are recorded
#' without retrieving additional data.
#'
#' @param file Local protein signature result paths.
#' @param format `"scan_tsv"` or `"entry_json"`.
#' @param keep_source_file Whether to include row-level source paths.
#' @return A ggchord_import collection with AA sequences,
#'   features$signature and a source report.
#' @export
#' @examples
#' file <- system.file("extdata", "P00517-signatures.tsv", package = "ggchord")
#' read_signature_matches(file)
read_signature_matches <- function(file, format = "scan_tsv", keep_source_file = FALSE) {

  caller <- "read_signature_matches()"
  format <- ggchord_match_arg(format, c("scan_tsv", "entry_json"))
  if (!is.logical(keep_source_file) || length(keep_source_file) != 1L || is.na(keep_source_file))
    ggchord_stop(caller, ': keep_source_file must be TRUE or FALSE')
  paths <- ggchord_resolve_files(file, NULL, 'read_signature_matches')
  if (format == 'entry_json') ggchord_conversion_require('jsonlite', caller)
  tables <- list(); reports <- list(); dictionary <- list(); raw <- list()
  for (i in seq_along(paths)) {
    text <- ggchord_read_text(paths[i], caller)
    input <- if (format == 'scan_tsv') ggchord_signature_tsv(text, caller) else
      ggchord_signature_json(jsonlite::fromJSON(paste(text, collapse = '\n'), simplifyVector = FALSE), caller)
    out <- ggchord_rbind_fill(input$rows)
    if (!is.null(out)) {
      out$.source_input <- rep(i, nrow(out))
      tables[[i]] <- ggchord_add_source_file(out, paths[i], keep_source_file)
    }
    dictionary[[i]] <- ggchord_rbind_fill(input$sequences)
    reports[[i]] <- list(file = paths[i], pagination = input$pagination)
    if (keep_source_file) raw[[i]] <- text
  }
  features <- ggchord_rbind_fill(tables) %||% data.frame()
  source <- ggchord_rbind_fill(dictionary)
  if (!is.null(source) && nrow(source)) {
    valid_md5 <- !is.na(source$source_md5) & nzchar(source$source_md5) & source$source_md5 != '-'
    if (any(valid_md5)) {
      md5_by_id <- split(tolower(source$source_md5[valid_md5]), source$seq_id[valid_md5])
      bad <- which(vapply(md5_by_id, function(v) length(unique(v)) > 1L, logical(1L)))
      if (length(bad)) ggchord_stop(caller, ': conflicting source MD5 declarations for ', names(md5_by_id)[bad[1L]])
    }
  }
  sequence_rows <- lapply(Filter(Negate(is.null), dictionary), function(d)
    data.frame(seq_id = d$seq_id, length = d$source_length))
  features$label <- features$anno
  ggchord_import_collection(ggchord_alignment_dictionary(sequence_rows, 'aa', caller),
    features = list(signature = features),
    report = list(format = format, records = reports, raw_files = if (keep_source_file) setNames(raw, paths),
      coordinates = 'declared AA full lengths and 1-based-inclusive source intervals; no shift',
      score_semantics = 'opaque native member-library evidence; not a common confidence measure'))
}
