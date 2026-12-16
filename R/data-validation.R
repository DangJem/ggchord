ggchord_validation_issues <- function() {
  data.frame(severity = character(), code = character(), source = character(),
    table = character(), row = integer(), column = character(), message = character())
}

ggchord_data_validation_result <- function(issues, action, caller, checks_run,
                                            checks_skipped, ...) {
  warnings <- issues$severity == "warning"
  errors <- issues$severity == "error"
  result <- structure(list(valid = !any(errors), issues = issues,
    summary = c(errors = sum(errors), warnings = sum(warnings)),
    checks_run = checks_run, checks_skipped = checks_skipped, ...),
    class = "ggchord_validation")
  if (action == "error" && any(errors)) {
    ggchord_abort(paste0(caller, ": ", issues$message[which(errors)[1L]]),
      class = "ggchord_validation_error", report = result)
  }
  if (action == "warn" && nrow(issues)) {
    rlang::warn(paste0(caller, ": ", nrow(issues), " data issue(s). ", issues$message[1L]),
      class = "ggchord_validation_warning", report = result)
  }
  result
}

ggchord_data_endpoints <- function(data, role, location = NULL) {
  switch(role,
    sequence = list(seq_id = "length"),
    feature = list(seq_id = ggchord_annotation_coordinates(location %||%
      ggchord_annotation_location(data))),
    link = if (all(c("pos", "pos2") %in% names(data)) &&
      !any(c("start", "end", "start2", "end2") %in% names(data))) {
      list(seq_id = "pos", seq_id2 = "pos2")
    } else list(seq_id = c("start", "end"), seq_id2 = c("start2", "end2")),
    track = if (any(c("start", "end") %in% names(data))) list(seq_id = c("start", "end")) else
      list(seq_id = "pos"),
    alignment = list(row_id = "column", seq_id = "pos"))
}

ggchord_data_validate_table <- function(data, role, references, enabled, add) {
  if (!is.data.frame(data)) {
    if (enabled("schema")) add("not_dataframe", "Expected a data frame")
    return(invisible(NULL))
  }
  location <- NULL
  if (role == "feature") {
    location <- tryCatch(ggchord_annotation_location(data), error = identity)
    if (inherits(location, "error")) {
      if (enabled("schema") || enabled("coordinates")) add("invalid_annotation_location",
        conditionMessage(location), column = "location_kind")
      location <- "interval"
    }
  }
  endpoints <- ggchord_data_endpoints(data, role, location)
  required <- c(names(endpoints), unlist(endpoints, use.names = FALSE),
    switch(role, alignment = c("alignment_id", "letter", "alphabet")))
  if (enabled("schema")) {
    for (column in setdiff(required, names(data))) {
      add("missing_column", paste("Missing required column", column), column = column)
    }
    if (anyDuplicated(names(data))) add("duplicate_column", "Column names must be unique")
    for (key in intersect(names(endpoints), names(data))) {
      values <- data[[key]]
      if (is.atomic(values)) {
        add("invalid_id", paste(key, "must contain nonempty IDs"),
          which(is.na(values) | !nzchar(as.character(values))), key)
      } else add("invalid_id", paste(key, "must be an identifier column"), column = key)
    }
    if (role == "sequence" && "seq_id" %in% names(data)) {
      add("duplicate_id", "Reference IDs must be unique", which(duplicated(data$seq_id)), "seq_id")
      if (!nrow(data)) add("empty_reference", "At least one complete reference is required")
    }
    if (role == "sequence") {
      topology <- data[["topology"]]
      circular <- data[["circular"]]
      add("invalid_topology", "topology must be linear or circular",
        which(!is.na(topology) & !topology %in% ggchord_sequence_topologies), "topology")
      if (!is.null(circular) && !is.logical(circular))
        add("invalid_circular", "circular must be logical", column = "circular")
      if (!is.null(topology) && is.logical(circular))
        add("conflicting_topology", "circular and topology disagree",
          which(topology %in% ggchord_sequence_topologies & !is.na(circular) &
            (topology == "circular") != circular), "topology")
    }
    if (role == "feature") {
      for (id in intersect(c("entity_id", "feature_id", "site_id"), names(data))) {
        value <- data[[id]]
        if (!is.atomic(value) || !is.null(dim(value)))
          add("invalid_id", paste(id, "must be an identifier column"), column = id)
      }
      strand <- as.character(data[["strand"]])
      invalid <- !is.na(strand) & !strand %in% ggchord_feature_strands
      add("invalid_strand", "strand must be '+', '-', '*', '.', or '+/-'",
        which(invalid), "strand")
      if ("directionality" %in% names(data)) {
        expected <- ggchord_direction_strand(data[["directionality"]])
        add("invalid_directionality", "directionality must be forward, reverse, bidirectional or none",
          which(is.na(expected)), "directionality")
        if (length(strand)) {
          strand[is.na(strand) | strand == "*"] <- "."
          add("conflicting_strand", "strand and directionality describe conflicting directions",
            which(!invalid & !is.na(expected) & strand != expected), "strand")
        }
      }
      if (identical(location, "cut") && "cut_status" %in% names(data)) {
        status <- ggchord_annotation_cut_status(data)
        add("invalid_cut_status", "cut_status must agree with the known interbase positions",
          which(is.na(data$cut_status) | data$cut_status != status), "cut_status")
      }
    }
  }
  # Membership uses keys alone. A missing or nonnumeric length must not
  # silently disable it, and an ambiguous key cannot choose the first row.
  reference_ids <- NULL
  if (!is.null(references) && role %in% c("link", "feature", "track") &&
      (enabled("references") || enabled("coordinates") || enabled("units"))) {
    ids <- if (is.data.frame(references)) references[["seq_id"]]
    if (is.null(ids) || !is.atomic(ids) || !is.null(dim(ids)) || anyDuplicated(names(references))) {
      add("invalid_reference_dictionary", "Reference dictionary needs a unique seq_id column",
        column = "seq_id")
      references <- NULL
    } else if (anyDuplicated(as.character(ids))) {
      add("duplicate_reference_id", "Reference dictionary IDs must be unique", column = "seq_id")
      references <- NULL
    } else {
      reference_ids <- ids
    }
  }
  for (key in names(endpoints)) {
    columns <- intersect(endpoints[[key]], names(data))
    ref_match <- NULL
    if (!is.null(reference_ids)) {
      obs <- data[[key]]
      if (is.null(obs) || !is.atomic(obs) || !is.null(dim(obs))) {
        if (enabled("references") && !enabled("schema"))
          add("invalid_id", paste(key, "must identify an observation reference"), column = key)
      } else {
        ref_match <- match(obs, reference_ids)
        ref_match[is.na(obs) | !nzchar(trimws(as.character(obs)))] <- NA_integer_
        if (enabled("references"))
          add("unknown_reference", "Observation reference is absent from the dictionary",
            which(is.na(ref_match)), key)
      }
    }
    if (!length(columns) || !enabled("coordinates")) next
    limits <- NULL
    if (!is.null(ref_match)) {
      sizes <- references[["length"]]
      limits <- if (is.numeric(sizes) && is.null(dim(sizes))) sizes[ref_match] else
        rep(NA_real_, length(ref_match))
      invalid <- !is.na(ref_match) & (!is.finite(limits) | limits < 1 |
        limits > 2^53 - 1 | limits != floor(limits))
      add("invalid_reference_length", "Matched reference requires a positive integer length",
        which(invalid), key)
      limits[invalid] <- NA_real_
    }
    for (column in columns) {
      values <- data[[column]]
      if (!is.numeric(values) || !is.null(dim(values))) {
        add("invalid_coordinate_type", paste(column, "must be a numeric vector"), column = column)
        next
      }
      bad <- !is.finite(values) | values < 1 | values > 2^53 - 1 | values != floor(values)
      if (role == "alignment" && column == "pos") {
        gaps <- if (is.logical(data$is_gap)) data$is_gap %in% TRUE else rep(FALSE, length(values))
        bad <- (bad & !gaps) | (gaps & !is.na(values))
      }
      add("invalid_coordinate", paste(column, "must contain valid one-based coordinates"),
        which(bad), column)
      if (!is.null(ref_match)) {
        add("out_of_range", paste(column, "is outside its reference"),
          which(values > limits), column)
      }
    }
    if (length(columns) == 2L && all(vapply(data[columns], is.numeric, logical(1)))) {
      add("reversed_interval", "Interval endpoints must be ordered", which(data[[columns[1L]]] >
        data[[columns[2L]]]), columns[1L])
    }
    if (identical(location, "cut")) {
      for (column in intersect(ggchord_annotation_cut_columns, names(data))) {
        values <- data[[column]]
        if (!ggchord_interbase_numeric(values)) {
          add("invalid_coordinate_type", paste(column, "must be numeric or missing"), column = column)
          next
        }
        add("invalid_coordinate", paste(column, "must contain nonnegative integral interbase boundaries or NA"),
          which(ggchord_invalid_interbase(values)), column)
        if (!is.null(ref_match)) add("out_of_range", paste(column, "is outside its reference"),
          which(values > limits), column)
      }
    }
  }
  if (enabled("coordinates") && "identity_pct" %in% names(data)) {
    values <- data$identity_pct
    if (!is.numeric(values)) add("invalid_pident", "identity_pct must be numeric", column = "identity_pct")
    else add("invalid_pident", "identity_pct must be a percentage in [0, 100]",
      which(!is.na(values) & (!is.finite(values) | values < 0 | values > 100)), "identity_pct")
  }
  if (enabled("coordinates") && role == "link" && "alignment_length" %in% names(data)) {
    value <- data[["alignment_length"]]
    if (!is.atomic(value) || !is.null(dim(value))) {
      add("invalid_alignment_length", "alignment_length must be a vector of exact counts or NA",
        column = "alignment_length")
    } else {
      add("invalid_alignment_length", "alignment_length must be a positive exact integer or NA",
        which(ggchord_alignment_invalid_length(value)), "alignment_length")
    }
  }
  if (enabled("coordinates") && identical(location, "interval") && "segments" %in% names(data) &&
      all(c("start", "end") %in% names(data)) && is.numeric(data$start) && is.numeric(data$end)) {
    error <- tryCatch({ ggchord_validate_feature_segments(data, "validate_ggchord_data()"); NULL },
      error = identity)
    if (!is.null(error)) add("invalid_segments", conditionMessage(error), column = "segments")
  }
  if (enabled("coordinates") && role == "alignment" && "source_length" %in% names(data)) {
    source_length <- data[["source_length"]]
    invalid <- ggchord_alignment_invalid_length(source_length)
    add("invalid_source_length", "source_length must be a positive exact integer",
      which(invalid), "source_length")
    position <- data[["pos"]]
    if (is.numeric(source_length) && is.numeric(position)) {
      add("out_of_range", "pos exceeds its declared source_length",
        which(!invalid & position > source_length), "pos")
    }
  }
  if (enabled("schema") && role == "alignment") {
    if ("alignment_id" %in% names(data)) {
      ids <- data[["alignment_id"]]
      if (!is.atomic(ids) || !is.null(dim(ids))) {
        add("invalid_alignment_id", "alignment_id must be an identifier column", column = "alignment_id")
      } else {
        add("invalid_alignment_id", "alignment_id must identify the alignment for each cell",
          which(is.na(ids) | !nzchar(as.character(ids))), "alignment_id")
      }
    }
    if ("is_gap" %in% names(data)) {
      if (!is.logical(data$is_gap)) add("invalid_gap", "is_gap must be logical", column = "is_gap")
      else add("invalid_gap", "is_gap must be known for each cell", which(is.na(data$is_gap)), "is_gap")
    }
    if (all(c("letter", "is_gap") %in% names(data)) && is.logical(data$is_gap)) {
      letter <- as.character(data$letter)
      bad <- is.na(letter) | nchar(letter) != 1L | ((letter %in% c(".", "-")) != data$is_gap)
      add("invalid_symbol", "Characters and gap status must agree", which(bad), "letter")
    }
    if ("alphabet" %in% names(data)) add("invalid_alphabet", "Alphabet must be DNA, RNA, or AA",
      which(!data$alphabet %in% c("DNA", "RNA", "AA")), "alphabet")
    if ("source_scope" %in% names(data)) add("invalid_source_scope", "source_scope must be source or fragment",
      which(!is.na(data$source_scope) & !data$source_scope %in% c("source", "fragment")), "source_scope")
    if (all(c("row_id", "column") %in% names(data))) {
      context <- intersect(c("alignment_id", "row_id", "column"), names(data))
      add("duplicate_cell", "Each alignment row and column must identify one cell",
        which(duplicated(data[context])), "column")
    }
  }
  if (enabled("units")) {
    units <- data[["seq_unit"]]
    if (identical(location, "cut")) {
      add("invalid_cut_unit", "Interbase cut boundaries require bp coordinates",
        which(!is.na(units) & units != "bp"), "seq_unit")
      if (is.data.frame(references) && "seq_id" %in% names(data)) {
        reference_units <- references[["seq_unit"]][match(data$seq_id, references$seq_id)]
        add("invalid_cut_unit", "Interbase cut boundaries require a bp reference",
          which(!is.na(reference_units) & reference_units != "bp"), "seq_unit")
      }
    }
    for (key in intersect(c("seq_id", "seq_id2"), names(endpoints))) {
      field <- if (key == "seq_id2" && "seq_unit2" %in% names(data)) "seq_unit2" else "seq_unit"
      units <- data[[field]]
      add("invalid_unit", "Sequence units must be bp or aa", which(!is.na(units) &
        !units %in% c("bp", "aa")), field)
      expected <- if (is.data.frame(references)) references[["seq_unit"]]
      if (!is.null(units) && !is.null(expected) && !role %in% c("sequence", "alignment")) {
        unit <- expected[match(data[[key]], references$seq_id)]
        add("unit_mismatch", "Observation and reference sequence units disagree",
          which(!is.na(units) & !is.na(unit) & units != unit), field)
      }
    }
  }
  if (enabled("provenance") && ".source_row" %in% names(data)) {
    rows <- data$.source_row
    if (!is.numeric(rows)) add("invalid_source_row", "Source rows must be numeric", column = ".source_row")
    else add("invalid_source_row", "Source rows must be positive integers",
      which(!is.na(rows) & (!is.finite(rows) | rows < 1 | rows != floor(rows))), ".source_row")
  }
  if (enabled("duplicates") && nrow(data)) {
    keys <- data[setdiff(names(data), c(".source_row", ".source_line", ".source_file",
      ".source_input", ".source_token"))]
    if (length(keys)) add("duplicate_row", "Duplicate data record", which(duplicated(keys)),
      severity = "warning")
  }
  invisible(NULL)
}

#' Validate explicit biological data contracts
#'
#' @param x A collection or one data frame.
#' @param role The role of a single table.
#' @param sequences Optional reference data for a single observation table.
#' @param action Report, warn, or signal an error with the complete report.
#' @param checks Which checks to run. The schema check includes declared
#'   reference topology, feature location, strand and directionality. Track
#'   location tables can omit values; individual numeric geoms check their
#'   value requirements.
#'   The coordinates check includes declared alignment source lengths.
#' @return A validation result with source and row information for each issue.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' genes <- data.frame(
#'   seq_id = c("A", "A", "B"), feature_id = c("g1", "g2", "g3"),
#'   start = c(100, 400, 150), end = c(240, 620, 380),
#'   strand = c("+", "-", "+"), label = c("g1", "g2", "g3"),
#'   type = c("CDS", "tRNA", "CDS")
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' bundle <- ggchord_data(seqs, features=list(genes=genes), links=list(blast=links))
#' report <- validate_ggchord_data(bundle)
#' report$issues
#' validate_ggchord_data(genes, role="feature", sequences=seqs, action="error")
validate_ggchord_data <- function(x, role = NULL, sequences = NULL, action = "report",
                                  checks = c("schema", "coordinates", "units", "references", "provenance")) {

  caller <- "validate_ggchord_data()"
  action <- ggchord_match_arg(action, c("report", "warn", "error"))
  roles <- c(features = "feature", links = "link", tracks = "track", alignments = "alignment")
  allowed_checks <- c("schema", "coordinates", "units", "references", "provenance", "duplicates")
  if (!is.character(checks) || anyNA(checks) || any(!checks %in% allowed_checks))
    ggchord_stop(caller, ": unknown check")
  checks <- unique(checks)
  grouped <- ggchord_is_data_collection(x)
  if (grouped && (!is.null(role) || !is.null(sequences))) {
    ggchord_stop(caller, ": a collection defines its own roles and references")
  }
  if (grouped) sequences <- x$sequences
  if (!grouped && is.null(role)) ggchord_stop(caller, ": role is required for a single table")
  if (!grouped) role <- ggchord_match_arg(role, c("sequence", unname(roles)))
  if (!grouped && identical(role, "sequence")) sequences <- x
  skipped <- if (is.null(sequences)) intersect(checks, "references") else character()
  checks_run <- setdiff(checks, skipped)
  enabled <- function(check) check %in% checks_run
  issues <- list()
  check_table <- function(data, role, table, source = table) {
    add <- function(code, message, row = NA_integer_, column = NA_character_, severity = "error") {
      if (!length(row)) return(invisible(NULL))
      issues[[length(issues) + 1L]] <<- data.frame(severity = severity, code = code,
        source = source, table = table, row = as.integer(row), column = column, message = message)
      invisible(NULL)
    }
    ggchord_data_validate_table(data, role, sequences, enabled, add)
  }
  if (grouped) {
    check_table(sequences, "sequence", "sequences")
    for (collection in names(roles)) {
      tables <- x[[collection]]
      for (table in names(tables)) check_table(tables[[table]], roles[[collection]],
        table, paste(collection, table, sep = "/"))
    }
  } else {
    check_table(x, role, role)
  }
  issues <- if (length(issues)) do.call(rbind, issues) else ggchord_validation_issues()
  ggchord_data_validation_result(issues, action, caller, checks_run, skipped)
}

#' Validate an explicit genome and contig hierarchy
#' @param sequences Reference dictionary with genome_id foreign keys.
#' @param genomes Genome table keyed by genome_id.
#' @param action Report, warn, or signal an error with the complete report.
#' @return A validation result and a table of contigs belonging to each genome.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   seq_unit = "bp", topology = "linear"
#' )
#'
#' ref <- seqs
#' ref$genome_id <- c("genomeA", "genomeB")
#' genomes <- data.frame(genome_id=c("genomeA", "genomeB"))
#' validate_ggchord_hierarchy(ref, genomes)
validate_ggchord_hierarchy <- function(sequences, genomes, action = "report") {

  action <- ggchord_match_arg(action, c("report", "warn", "error"))
  reference <- validate_ggchord_data(sequences, role = "sequence")
  seq_key <- sequences
  genome_key <- genomes
  if (is.data.frame(seq_key)) {
    seq_key$genome <- seq_key[["genome_id"]]
  }
  if (is.data.frame(genome_key)) {
    genome_key$genome <- genome_key[["genome_id"]]
  }
  relations <- ggchord_validate_hierarchy_keys(seq_key, genome_key)
  issues <- relations$issues
  issues$column[issues$column %in% "genome"] <- "genome_id"
  issues$code <- issues$category
  issues$source <- ifelse(issues$table == "seq", "sequences", "genomes")
  issues$table <- issues$source
  hierarchy <- relations$contigs
  names(hierarchy)[names(hierarchy) == "genome"] <- "genome_id"
  names(hierarchy)[names(hierarchy) == "n_contigs"] <- "n_sequences"
  names(hierarchy)[names(hierarchy) == "sequence_rows"] <- "source_rows"
  ggchord_data_validation_result(rbind(reference$issues, issues[names(reference$issues)]),
    action, "validate_ggchord_hierarchy()", c(reference$checks_run, "hierarchy"),
    reference$checks_skipped, hierarchy = hierarchy)
}
