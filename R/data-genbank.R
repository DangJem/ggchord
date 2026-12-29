# Mature optional parsing, with an explicit process boundary and provenance.
# Parser documentation: https://biopython.org/docs/latest/api/Bio.SeqIO.html
# Locations: https://biopython.org/docs/latest/api/Bio.SeqFeature.html

ggchord_record_parser_script <- function() r"---(
import json, sys
try:
    import Bio
    from Bio import SeqIO
except ImportError:
    raise SystemExit('The selected Python environment needs the optional biopython package; install it there, or import FASTA/GFF3/BED tables instead.')

with open(sys.argv[1], encoding='utf-8') as handle:
    config = json.load(handle)

def preserve(value):
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, dict):
        return {str(key): preserve(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [preserve(item) for item in value]
    result = {'source_class': type(value).__name__, 'representation': str(value)}
    if hasattr(value, '__dict__'):
        result['fields'] = preserve(vars(value))
    return result

def boundary(value, start=False):
    try:
        coordinate = int(value) + (1 if start else 0)
    except (TypeError, ValueError):
        coordinate = None
    return {'coordinate': coordinate, 'source': str(value),
            'source_class': type(value).__name__}

def parse_local(path):
    with open(path, encoding='utf-8-sig') as handle:
        yield from SeqIO.parse(handle, 'genbank')

records = []
for path in config['files']:
    for index, record in enumerate(parse_local(path), 1):
        features = []
        for number, feature in enumerate(record.features, 1):
            location = feature.location
            parts = []
            if location is not None:
                for part in location.parts:
                    parts.append({'start': boundary(part.start, True),
                        'end': boundary(part.end), 'strand': part.strand,
                        'ref': part.ref, 'ref_db': part.ref_db,
                        'source_location': str(part)})
            features.append({'source_feature': number, 'source_id': feature.id,
                'type': feature.type, 'qualifiers': preserve(feature.qualifiers),
                'source_location': str(location),
                'operator': getattr(location, 'operator', None), 'parts': parts})
        try:
            length = len(record.seq)
        except (TypeError, ValueError):
            length = None
        records.append({'seq_id': record.id, 'name': record.name,
            'description': record.description, 'length': length,
            'sequence_defined': getattr(record.seq, 'defined', None),
            'annotations': preserve(record.annotations),
            'dbxrefs': preserve(record.dbxrefs), 'features': features,
            'source_file': path, 'source_record': index})
with open(sys.argv[2], 'w', encoding='utf-8') as handle:
    json.dump({'parser_version': Bio.__version__, 'records': records}, handle,
              ensure_ascii=False, allow_nan=False)
)---"

#' Read reference and feature records from GenBank
#'
#' Read the source dictionary and source-backed feature positions with
#' Biopython. Joined, partial, and origin-crossing locations retain their
#' segments and source boundary information.
#'
#' @param file Local GenBank paths.
#' @param feature_types Optional set of feature types.
#' @param lengths Optional named complete lengths for referenced records.
#' @param python Python executable with Biopython available.
#' @param unsupported `"error"` stops at unsupported locations.
#'   `"report"` retains unplaced records in the report.
#' @param keep_source_file Whether to include row-level source paths.
#' @return A ggchord_import collection with sequences, features$annotation,
#'   and a source and parser report.
#' @export
#' @examples
#' \dontrun{
#' f <- system.file("extdata", "tutorial", "pUC19c-L09137.2.gb",
#'   package = "ggchord")
#' x <- read_genbank(f, feature_types = "CDS", python = "python3")
#' head(x$features$annotation)
#' }
read_genbank <- function(file, feature_types = NULL,
    lengths = NULL, python = "python3", unsupported = "error",
    keep_source_file = FALSE) {

  caller <- "read_genbank()"
  unsupported <- ggchord_match_arg(unsupported, c("error", "report"))
  paths <- ggchord_resolve_files(file, NULL, "read_genbank")
  if (!is.null(feature_types) && (!is.character(feature_types) || !length(feature_types) ||
      anyNA(feature_types) || any(!nzchar(feature_types)))) ggchord_stop(
    caller, ": feature_types must be NULL or nonempty feature type names")
  if (!is.logical(keep_source_file) || length(keep_source_file) != 1L || is.na(keep_source_file))
    ggchord_stop(caller, ": keep_source_file must be TRUE or FALSE")
  result <- ggchord_parse_external_source(ggchord_record_parser_script(),
    list(files = unname(as.list(normalizePath(paths)))), python, caller)
  parsed <- result$data
  messages <- result$messages
  records <- parsed$records
  if (!length(records)) ggchord_stop(caller, ": no GenBank records were parsed")
  seqs <- list(); features <- list(); unplaced <- list(); feature_files <- list()
  strand_label <- function(x) if (is.null(x)) "." else if (x == 1) "+" else if (x == -1) "-" else "."
  qualifier <- function(x, key) {
    value <- x[[key]]
    if (is.null(value) || !length(value)) return(NA_character_)
    as.character(value[[1L]])
  }
  integer_qualifier <- function(x, key, maximum = Inf) {
    value <- qualifier(x, key)
    if (is.na(value)) return(NA_real_)
    number <- suppressWarnings(as.numeric(value))
    if (!grepl("^[0-9]+$", value) || !is.finite(number) || number < 1 || number > maximum)
      ggchord_stop(caller, ": invalid source ", key, " qualifier: ", value)
    number
  }
  for (record in records) {
    seq_id <- record$seq_id
    if (is.null(seq_id) || !nzchar(seq_id) || seq_id == "<unknown id>")
      ggchord_stop(caller, ": each source record needs an explicit identifier")
    if (identical(tolower(record$annotations$molecule_type %||% ""), "protein"))
      ggchord_stop(caller, ": protein record '", seq_id, "' requires an explicit protein-coordinate workflow")
    length <- record$length %||% NA_real_
    if (length == 0 || is.na(length)) length <- NA_real_
    topology <- record$annotations$topology %||% NA_character_
    seq_row <- data.frame(seq_id = seq_id, length = length,
      circular = if (is.na(topology)) NA else topology == "circular",
      name = record$name, description = record$description,
      sequence_defined = record$sequence_defined %||% NA, .source_record = record$source_record,
      stringsAsFactors = FALSE)
    seqs[[length(seqs) + 1L]] <- ggchord_add_source_file(seq_row, record$source_file, keep_source_file)
    for (feature in record$features) {
      if (!is.null(feature_types) && !feature$type %in% feature_types) next
      reason <- character()
      parts <- feature$parts
      if (!length(parts)) reason <- "missing location"
      if (length(parts)) {
        if (any(vapply(parts, function(x) !is.null(x$ref) || !is.null(x$ref_db), logical(1))))
          reason <- c(reason, "remote location")
        classes <- unlist(lapply(parts, function(x) c(x$start$source_class, x$end$source_class)))
        if (any(!classes %in% c("ExactPosition", "BeforePosition", "AfterPosition")))
          reason <- c(reason, "unsupported fuzzy boundary")
        if (any(vapply(parts, function(x) is.null(x$start$coordinate) ||
            is.null(x$end$coordinate) || x$end$coordinate < x$start$coordinate, logical(1))))
          reason <- c(reason, "missing or zero-width interval")
        strands <- vapply(parts, function(x) strand_label(x$strand), character(1))
        if (length(unique(strands)) > 1L) reason <- c(reason, "mixed strands")
      }
      if (length(reason)) {
        entry <- list(seq_id = seq_id, source_file = record$source_file,
          source_record = record$source_record, source_feature = feature$source_feature,
          reason = paste(unique(reason), collapse = "; "), feature = feature)
        if (unsupported == "error") ggchord_stop(caller, ": ", seq_id,
          " feature ", feature$source_feature, ": ", entry$reason,
          "; use unsupported = 'report' to retain it without guessed geometry")
        unplaced[[length(unplaced) + 1L]] <- entry
        next
      }
      segments <- do.call(rbind, lapply(seq_along(parts), function(i) {
        part <- parts[[i]]
        data.frame(start = part$start$coordinate, end = part$end$coordinate,
          strand = strand_label(part$strand), segment_index = i, segment_order = i,
          segment_type = "standard", source_start = part$start$source,
          source_end = part$end$source, start_class = part$start$source_class,
          end_class = part$end$source_class, stringsAsFactors = FALSE)
      }))
      ids <- c(ID = qualifier(feature$qualifiers, "ID"),
        protein_id = if (feature$type == "CDS") qualifier(feature$qualifiers, "protein_id") else NA_character_,
        locus_tag = qualifier(feature$qualifiers, "locus_tag"),
        source_id = if (feature$source_id == "<unknown id>") NA_character_ else feature$source_id)
      ids <- ids[!is.na(ids) & nzchar(ids)]
      labels <- vapply(c("product", "gene", "locus_tag"), function(key)
        qualifier(feature$qualifiers, key), character(1))
      labels <- labels[!is.na(labels) & nzchar(labels)]
      row <- data.frame(seq_id = seq_id, start = min(segments$start), end = max(segments$end),
        strand = segments$strand[1L], type = feature$type,
        feature_id = if (length(ids)) unname(ids[1L]) else NA_character_,
        feature_id_source = if (length(ids)) names(ids)[1L] else NA_character_,
        anno = if (length(labels)) labels[1L] else NA_character_,
        source_location = feature$source_location,
        location_operator = feature$operator %||% NA_character_,
        partial_start = any(segments$start_class != "ExactPosition"),
        partial_end = any(segments$end_class != "ExactPosition"),
        .source_record = record$source_record, .source_feature = feature$source_feature,
        stringsAsFactors = FALSE)
      row$segments <- I(list(segments))
      row$codon_start <- integer_qualifier(feature$qualifiers, "codon_start", 3)
      row$codon_start_source <- if (is.na(row$codon_start)) "missing" else "qualifier"
      if (feature$type == "CDS" && is.na(row$codon_start) &&
          is.na(qualifier(feature$qualifiers, "codon_start"))) {
        row$codon_start <- 1L
        row$codon_start_source <- "format-default"
      }
      row$genetic_code <- integer_qualifier(feature$qualifiers, "transl_table")
      first_part <- segments[1L, ]
      last_part <- segments[nrow(segments), ]
      row$partial5 <- if (row$strand == "-") first_part$end_class != "ExactPosition" else
        if (row$strand == "+") first_part$start_class != "ExactPosition" else NA
      row$partial3 <- if (row$strand == "-") last_part$start_class != "ExactPosition" else
        if (row$strand == "+") last_part$end_class != "ExactPosition" else NA
      row$bound_partial5 <- row$partial5
      row$bound_partial3 <- row$partial3
      row$partial5_source <- if (isTRUE(row$partial5)) "boundary" else "no-recorded-partial-evidence"
      row$partial3_source <- if (isTRUE(row$partial3)) "boundary" else "no-recorded-partial-evidence"
      if (feature$type == "CDS" && !is.na(row$codon_start) && row$codon_start %in% 1:3) {
        if (row$codon_start > 1L) {
          row$partial5 <- TRUE
          row$partial5_source <- if (isTRUE(row$bound_partial5)) "boundary+codon-start" else "codon-start"
        }
        coding_width <- sum(segments$end - segments$start + 1) - row$codon_start + 1
        if (coding_width > 0 && coding_width %% 3 != 0) {
          row$partial3 <- TRUE
          row$partial3_source <- if (isTRUE(row$bound_partial3)) "boundary+coding-remainder" else "coding-remainder"
        }
      }
      exception <- unlist(feature$qualifiers[intersect(c("transl_except", "exception"),
        names(feature$qualifiers))], use.names = FALSE)
      row$translation_exception <- if (length(exception)) paste(exception, collapse = "; ") else NA_character_
      row$qualifiers <- I(list(feature$qualifiers))
      parents <- feature$qualifiers$Parent %||% list()
      row$parent_ids <- I(list(unlist(lapply(parents, function(x)
        strsplit(as.character(x), ",", fixed = TRUE)[[1L]]), use.names = FALSE)))
      features[[length(features) + 1L]] <- ggchord_add_source_file(row, record$source_file, keep_source_file)
      feature_files[[length(feature_files) + 1L]] <- record$source_file
    }
  }
  seq_data <- as_ggchord_seq(do.call(rbind, seqs), lengths = lengths)
  feature_data <- if (length(features)) ggchord_rbind_fill(features) else data.frame(
    seq_id = character(), start = numeric(), end = numeric(), strand = character(),
    type = character(), feature_id = character(), stringsAsFactors = FALSE)
  if (nrow(feature_data)) {
    reference <- seq_data$length[match(feature_data$seq_id, seq_data$seq_id)]
    if (any(feature_data$start < 1 | feature_data$end > reference))
      ggchord_stop(caller, ": parsed feature intervals lie outside their declared sequence lengths")
  }
  provenance <- list(format = "GenBank", files = paths,
    parser = "Bio.SeqIO.parse", parser_version = parsed$parser_version,
    input_coordinates = "INSDC", output_coordinates = "1-based-inclusive")
  record_files <- vapply(records, function(x) x$source_file, character(1))
  sequence_provenance <- feature_provenance <- provenance
  sequence_provenance$rows_per_file <- vapply(normalizePath(paths), function(path)
    sum(record_files == path), integer(1))
  feature_files <- unlist(feature_files, use.names = FALSE)
  if (is.null(feature_files)) feature_files <- character()
  feature_provenance$rows_per_file <- vapply(normalizePath(paths), function(path)
    sum(feature_files == path), integer(1))
  feature_provenance$annotation_files <- normalizePath(paths)
  feature_data$.source_input <- match(feature_files, feature_provenance$annotation_files)
  attr(seq_data, "ggchord_import") <- sequence_provenance
  attr(feature_data, "ggchord_import") <- feature_provenance
  feature_data$label <- feature_data$anno
  ggchord_import_collection(as_ggchord_seq(seq_data), features = list(annotation = feature_data), report = list(
    parser = provenance,
    records = lapply(records, function(record) record[setdiff(names(record), c("features", "sequence"))]),
    raw_files = if (keep_source_file) setNames(lapply(paths, readLines, warn = FALSE), paths),
    parser_messages = messages, unplaced_features = unplaced))
}
