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

ggchord_data_table_role <- function(data, role) {
  location <- switch(role, features = "auto", feature = "interval", site = "site", cut = "cut")
  if (!is.null(location)) {
    location <- ggchord_annotation_location(data, location)
    return(if (location == "interval") "feature" else location)
  }
  switch(role,
    links = if (all(c("pos", "pos2") %in% names(data)) &&
      !any(c("start", "end", "start2", "end2") %in% names(data))) "point_link" else "interval_link",
    tracks = if (any(c("start", "end") %in% names(data))) "interval_signal" else "point_signal",
    alignments = "alignment",
    role)
}

ggchord_data_endpoints <- function(role) {
  required <- ggchord_schema[[role]]$required
  endpoints <- list(seq_id = intersect(required, c("length", "start", "end", "pos")))
  if ("seq_id2" %in% required)
    endpoints$seq_id2 <- intersect(required, c("start2", "end2", "pos2"))
  if (role %in% c("grid", "alignment")) endpoints$row_id <- "column"
  endpoints
}

ggchord_data_validate_table <- function(data, role, references, enabled, add) {
  if (!is.data.frame(data)) {
    if (enabled("schema")) add("not_dataframe", "Expected a data frame")
    return(invisible(NULL))
  }
  resolved <- tryCatch(ggchord_data_table_role(data, role), error = identity)
  if (inherits(resolved, "error")) {
    if (enabled("schema") || enabled("coordinates")) add("invalid_annotation_location",
      conditionMessage(resolved), column = "location_kind")
    if (role == "features") role <- "feature"
  } else {
    role <- resolved
  }
  endpoints <- ggchord_data_endpoints(role)
  required <- ggchord_schema[[role]]$required
  cells <- role %in% c("grid", "alignment")
  gap_chars <- if (cells) attr(data, "ggchord_gap_chars", exact = TRUE) %||% c(".", "-")
  if (cells) {
    checked <- tryCatch(ggchord_validate_gap_chars(gap_chars, "validate_ggchord_data()"), error = identity)
    if (inherits(checked, "error")) {
      if (enabled("schema")) add("invalid_gap", conditionMessage(checked), column = "letter")
      gap_chars <- c(".", "-")
    } else gap_chars <- checked
  }
  letter <- data[["letter"]]
  gaps <- if (cells && !is.null(dim(letter))) logical() else
    if (cells) letter %in% gap_chars else rep(FALSE, nrow(data))
  if (enabled("schema")) {
    for (column in setdiff(required, names(data))) {
      add("missing_column", paste("Missing required column", column), column = column)
    }
    if (anyDuplicated(names(data))) add("duplicate_column", "Column names must be unique")
    ids <- intersect(required, c("seq_id", "seq_id2", "row_id", "instance_id"))
    if (cells && "row_id" %in% names(data)) ids <- union(ids, "row_id")
    for (key in intersect(ids, names(data))) {
      values <- data[[key]]
      if (is.atomic(values) && is.null(dim(values))) {
        add("invalid_id", paste(key, "must contain nonempty IDs"),
          which(is.na(values) | !nzchar(trimws(as.character(values)))), key)
      } else add("invalid_id", paste(key, "must be an identifier column"), column = key)
    }
    if (role == "reference") {
      if ("seq_id" %in% names(data)) {
        add("duplicate_id", "Reference IDs must be unique", which(duplicated(data$seq_id)), "seq_id")
        if (!nrow(data)) add("empty_reference", "At least one complete reference is required")
      }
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
      if ("sequence" %in% names(data) && "length" %in% names(data) &&
          is.character(data$sequence) && is.numeric(data$length)) {
        add("length_mismatch", "Declared length disagrees with sequence character count",
          which(!is.na(data$sequence) & !is.na(data$length) &
            nchar(data$sequence, type = "chars") != data$length), "length")
      }
    }
    if (role == "window") {
      add("duplicate_id", "Display instance IDs must be unique",
        which(duplicated(data[["instance_id"]])), "instance_id")
      orientation <- data[["orientation"]]
      if (!is.null(orientation))
        add("invalid_orientation", "Window orientation must be 1 or -1",
          which(is.na(orientation) | !orientation %in% c(-1, 1)), "orientation")
    }
    if (role %in% c("feature", "site", "cut")) {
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
      if (role == "cut" && "cut_status" %in% names(data)) {
        status <- ggchord_annotation_cut_status(data)
        add("invalid_cut_status", "cut_status must agree with the known interbase positions",
          which(is.na(data$cut_status) | data$cut_status != status), "cut_status")
      }
      if ("phase" %in% names(data) && is.numeric(data$phase)) {
        add("invalid_phase", "CDS phase must be 0, 1, or 2",
          which(!is.na(data$phase) & !data$phase %in% c(0, 1, 2)), "phase")
      }
    }
  }
  # Membership uses keys alone. A missing or nonnumeric length must not
  # silently disable it, and an ambiguous key cannot choose the first row.
  reference_ids <- NULL
  reference_matches <- list()
  resolved_point <- list()
  reference_domains <- if (is.data.frame(references))
    references[["domain_type"]] %||% rep("cell", nrow(references))
  if (!is.null(references) && role != "reference" &&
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
    position_offset <- 0
    if (!is.null(reference_ids) && key %in% c("seq_id", "seq_id2")) {
      obs <- data[[key]]
      if (is.null(obs) || !is.atomic(obs) || !is.null(dim(obs))) {
        if (enabled("references") && !enabled("schema"))
          add("invalid_id", paste(key, "must identify an observation reference"), column = key)
      } else {
        ref_match <- match(obs, reference_ids)
        # Focused cells keep source positions and identify their local reference
        # with locus_id. Use its origin only for comparison with window bounds.
        locus <- if (cells && "local_position" %in% names(data)) data[["locus_id"]]
        if (!is.null(locus) && is.atomic(locus) && is.null(dim(locus))) {
          source <- ggchord_focus_source(references)
          ref_match <- match(locus, reference_ids)
          ref_match[which(is.na(obs) | obs != source$seq_id[ref_match])] <- NA_integer_
          position_offset <- source$origin[ref_match] - 1
        }
        ref_match[is.na(obs) | !nzchar(trimws(as.character(obs)))] <- NA_integer_
        reference_matches[[key]] <- ref_match
        if (enabled("references"))
          add("unknown_reference", "Observation reference is absent from the dictionary",
            which(is.na(ref_match)), key)
      }
    }
    if (!length(columns) || !enabled("coordinates")) next
    limits <- NULL
    is_pt_row <- rep(FALSE, nrow(data))
    dom_col <- if (key == "seq_id2" && ("domain_type2" %in% names(data) ||
        !is.null(ref_match))) "domain_type2" else "domain_type"
    if (!is.null(ref_match)) {
      ref_d <- as.character(reference_domains[ref_match])
      is_pt_row <- !is.na(ref_d) & ref_d == "point"
    } else if (dom_col %in% names(data)) {
      dat_d <- as.character(data[[dom_col]])
      is_pt_row <- !is.na(dat_d) & dat_d == "point"
    } else if (!is.null(attr(data, "ggchord_resolved_domain_type", exact = TRUE))) {
      res_d <- attr(data, "ggchord_resolved_domain_type", exact = TRUE)
      if (!is.null(names(res_d)) && key %in% names(data)) {
        is_pt_row <- ggchord_is_point_domain(unname(res_d[as.character(data[[key]])]))
      } else {
        is_pt_row <- rep(any(ggchord_is_point_domain(res_d)), nrow(data))
      }
    }
    resolved_point[[key]] <- is_pt_row
    if (!is.null(ref_match)) {
      sizes <- references[["length"]]
      limits <- if (is.numeric(sizes) && is.null(dim(sizes))) sizes[ref_match] else
        rep(NA_real_, length(ref_match))
      invalid <- !is.na(ref_match) & ifelse(
        is_pt_row,
        !is.finite(limits) | limits <= 0,
        !is.finite(limits) | limits < 1 | limits > 2^53 - 1 | limits != floor(limits)
      )
      add("invalid_reference_length", "Matched reference requires a valid positive length",
        which(invalid), key)
      limits[invalid] <- NA_real_
    }
    for (column in columns) {
      values <- data[[column]]
      if (cells && column == "pos" && is.logical(values) && all(is.na(values)))
        values <- as.numeric(values)
      if (!is.numeric(values) || !is.null(dim(values))) {
        add("invalid_coordinate_type", paste(column, "must be a numeric vector"), column = column)
        next
      }
      bad <- ifelse(
        is_pt_row,
        !is.finite(values),
        !is.finite(values) | values < 1 | values > 2^53 - 1 | values != floor(values)
      )
      if (role == "reference" && column == "length") bad <- bad | values <= 0
      if (cells && column == "pos" && length(gaps) == length(values)) {
        bad <- (bad & !gaps) | (gaps & (!is.na(values) | is.nan(values)))
      }
      add("invalid_coordinate",
        if (any(is_pt_row)) paste(column, "must contain valid coordinates for its domain_type") else
          paste(column, "must contain valid one-based coordinates"),
        which(bad), column)
      if (!is.null(ref_match)) {
        ref_starts <- ggchord_domain_start(references$seq_id, references)[ref_match]
        local <- ifelse(is_pt_row, values - ref_starts, values - position_offset)
        out_bound <- ifelse(is_pt_row,
          local > limits | local < 0,
          local > limits | (values >= 1 & local < 1 & !is.na(limits)))
        add("out_of_range", paste(column, "is outside its reference"),
          which(out_bound), column)
      }
    }
    if (length(columns) == 2L && all(vapply(data[columns], function(x)
      is.numeric(x) && is.null(dim(x)), logical(1)))) {
      add("reversed_interval", "Interval endpoints must be ordered", which(data[[columns[1L]]] >
        data[[columns[2L]]]), columns[1L])
    }
    if (role == "cut") {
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
  link <- role %in% c("point_link", "interval_link")
  if (enabled("schema") && link && all(c("strand", "strand2", "direction") %in% names(data))) {
    s1 <- as.character(data$strand); s2 <- as.character(data$strand2)
    dir <- as.character(data$direction)
    known_s <- !is.na(s1) & !is.na(s2) & s1 %in% c("+", "-") & s2 %in% c("+", "-")
    expected <- ifelse(s1 == s2, "same", "reverse")
    norm_dir <- ifelse(dir == "opposite", "reverse", dir)
    bad_dir <- known_s & !is.na(norm_dir) & norm_dir %in% c("same", "reverse") & norm_dir != expected
    add("conflicting_direction", "direction conflicts with strand and strand2",
      which(bad_dir), "direction")
  }
  if (enabled("coordinates") && link && "identity_pct" %in% names(data)) {
    values <- data$identity_pct
    if (!is.numeric(values) || !is.null(dim(values)))
      add("invalid_identity_pct", "identity_pct must be numeric", column = "identity_pct")
    else add("invalid_identity_pct", "identity_pct must be a percentage in [0, 100]",
      which(!is.na(values) & (!is.finite(values) | values < 0 | values > 100)), "identity_pct")
  }
  if (enabled("coordinates") && link && "alignment_length" %in% names(data)) {
    value <- data[["alignment_length"]]
    if (!is.atomic(value) || !is.null(dim(value))) {
      add("invalid_alignment_length", "alignment_length must be a vector of exact counts or NA",
        column = "alignment_length")
    } else {
      add("invalid_alignment_length", "alignment_length must be a positive exact integer or NA",
        which(ggchord_alignment_invalid_length(value)), "alignment_length")
    }
  }
  if (enabled("coordinates") && role == "feature" && "segments" %in% names(data) &&
      all(c("start", "end") %in% names(data)) && is.numeric(data$start) && is.numeric(data$end)) {
    error <- tryCatch({
      domain <- ifelse(resolved_point$seq_id, "point", "cell")
      ggchord_validate_feature_segments(data, "validate_ggchord_data()", domain); NULL
    },
      error = identity)
    if (!is.null(error)) add("invalid_segments", conditionMessage(error), column = "segments")
  }
  if (enabled("coordinates") && cells && "source_length" %in% names(data)) {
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
  if (enabled("schema") && (cells || role == "residue")) {
    if (cells && "alignment_id" %in% names(data)) {
      ids <- data[["alignment_id"]]
      if (!is.atomic(ids) || !is.null(dim(ids))) {
        add("invalid_alignment_id", "alignment_id must be an identifier column", column = "alignment_id")
      } else {
        add("invalid_alignment_id", "alignment_id must identify the alignment for each cell",
          which(is.na(ids) | !nzchar(trimws(as.character(ids)))), "alignment_id")
      }
    }
    is_gap <- data[["is_gap"]]
    if (cells && !is.null(is_gap)) {
      if (!is.logical(is_gap) || !is.null(dim(is_gap))) {
        add("invalid_gap", "is_gap must be a logical vector", column = "is_gap")
      } else {
        add("invalid_gap", "is_gap must be known for each cell", which(is.na(is_gap)), "is_gap")
        if (length(gaps) == nrow(data))
          add("invalid_symbol", "Characters and gap status must agree", which(is_gap != gaps), "letter")
      }
    }
    alphabet <- data[["alphabet"]]
    letter <- data[["letter"]]
    valid_letters <- !is.null(letter) && (is.character(letter) || is.factor(letter)) && is.null(dim(letter))
    if (!is.null(letter)) {
      if (!valid_letters) {
        add("invalid_symbol", "letter must contain one non-whitespace character per cell", column = "letter")
      } else {
        letter <- as.character(letter)
        add("invalid_symbol", "letter must contain one non-whitespace character per cell",
          which(is.na(letter) | nchar(letter) != 1L | grepl("[[:space:]]", letter)), "letter")
      }
    }
    if (!is.null(alphabet)) {
      add("invalid_alphabet", "Alphabet must be DNA, RNA, or AA",
        which(!is.na(alphabet) & !alphabet %in% c("DNA", "RNA", "AA")), "alphabet")
      for (type in if (valid_letters) intersect(c("DNA", "RNA", "AA"), alphabet) else character()) {
        at <- which(alphabet == type)
        if (cells && length(gaps) == nrow(data)) at <- at[!gaps[at]]
        allowed <- ggchord_alphabet_letters(type)
        add("invalid_symbol", "Character is outside the declared alphabet",
          at[!toupper(letter[at]) %in% allowed], "letter")
      }
    }
    scope <- data[["source_scope"]]
    if (cells && !is.null(scope)) add("invalid_source_scope", "source_scope must be source or fragment",
      which(!scope %in% c("source", "fragment")), "source_scope")
    if (cells && "strand" %in% names(data)) add("invalid_strand", "Cell strands must be '+' or '-'",
      which(!data[["strand"]] %in% c("+", "-")), "strand")
    if (cells && all(c("row_id", "column") %in% names(data))) {
      context <- intersect(c("alignment_id", "row_id", "column"), names(data))
      add("duplicate_cell", "Each row and column must identify one cell",
        which(duplicated(data[context])), "column")
    }
  }
  if (enabled("units")) {
    domains <- data[["domain_type"]]
    if (role == "cut") {
      add("invalid_cut_domain", "Interbase cut boundaries require cell coordinates",
        which(!is.na(domains) & domains != "cell"), "domain_type")
      if (is.data.frame(references) && "seq_id" %in% names(data) && "domain_type" %in% names(references)) {
        cut_domains <- reference_domains[reference_matches[["seq_id"]]]
        add("invalid_cut_domain", "Interbase cut boundaries require a cell reference",
          which(!is.na(cut_domains) & cut_domains != "cell"), "domain_type")
      }
    }
    for (key in intersect(c("seq_id", "seq_id2"), names(endpoints))) {
      field <- if (key == "seq_id2" && ("domain_type2" %in% names(data) ||
          !is.null(reference_matches[[key]]))) "domain_type2" else "domain_type"
      if (field %in% names(data)) {
        domains <- data[[field]]
        bad_dom <- if (identical(role, "reference")) {
          which(is.na(domains) | !domains %in% ggchord_valid_domain_types)
        } else {
          which(!is.na(domains) & !domains %in% ggchord_valid_domain_types)
        }
        add("invalid_domain_type", "domain_type must be 'cell' or 'point'", bad_dom, field)
        expected <- reference_domains
        if (!is.null(domains) && !is.null(expected) && !is.null(reference_matches[[key]])) {
          dom <- expected[reference_matches[[key]]]
          add("domain_mismatch", "Observation and reference domain_type disagree",
            which(!is.na(domains) & !is.na(dom) & domains != dom), field)
        }
      }
    }
  }
  if (enabled("provenance") && ".source_row" %in% names(data)) {
    rows <- data$.source_row
    if (!is.numeric(rows)) add("invalid_source_row", "Source rows must be numeric", column = ".source_row")
    else add("invalid_source_row", "Source rows must be positive integers",
      which(!is.na(rows) & (!is.finite(rows) | rows < 1 | rows != floor(rows))), ".source_row")
  }
  if (enabled("provenance") && "record_key" %in% names(data)) {
    ev <- attr(data, "ggchord_evidence", exact = TRUE)
    if (is.data.frame(ev) && "record_key" %in% names(ev)) {
      add("missing_evidence", "record_key has no matching source evidence entry",
        which(!is.na(data$record_key) & !data$record_key %in% ev$record_key), "record_key")
    }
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
#' @param role The standard role of a single table: `"reference"`,
#'   `"feature"` (interval), `"site"`, `"cut"`, `"point_link"`,
#'   `"interval_link"`, `"point_signal"`, `"interval_signal"`,
#'   `"residue"`, `"grid"`, `"alignment"`, or `"window"`.
#'   Collections use the roles of their named tables; leave `role = NULL`.
#' @param sequences Optional reference data for a single observation table.
#' @param action Report, warn, or signal an error with the complete report.
#' @param checks Which checks to run. The schema check includes declared
#'   required fields for each [standard table][ggchord_data_contract], reference topology,
#'   annotation location and strand, and character metadata. Signal tables
#'   can omit values; individual numeric geoms check their value requirements.
#'   The coordinates check includes declared Grid and alignment source lengths.
#' @return A validation result with source and row information for each issue.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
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
#' validate_ggchord_data(genes, role = "feature", sequences = seqs, action = "error")
#'
#' grid <- as_ggchord_grid(c(A = "ACT", B = "AC"), alphabet = "DNA")
#' validate_ggchord_data(grid, role = "grid", sequences = seqs)
validate_ggchord_data <- function(x, role = NULL, sequences = NULL, action = "report",
                                  checks = c("schema", "coordinates", "units", "references", "provenance")) {

  caller <- "validate_ggchord_data()"
  action <- ggchord_match_arg(action, c("report", "warn", "error"))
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
  if (!grouped) role <- ggchord_match_choice(role, names(ggchord_schema), paste0(caller, ": role"))
  if (!grouped && identical(role, "reference")) sequences <- x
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
    check_table(sequences, "reference", "sequences")
    for (collection in c("features", "links", "tracks", "alignments")) {
      tables <- x[[collection]]
      for (table in names(tables)) check_table(tables[[table]], collection,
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
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' ref <- seqs
#' ref$genome_id <- c("genomeA", "genomeB")
#' genomes <- data.frame(genome_id=c("genomeA", "genomeB"))
#' validate_ggchord_hierarchy(ref, genomes)
validate_ggchord_hierarchy <- function(sequences, genomes, action = "report") {

  action <- ggchord_match_arg(action, c("report", "warn", "error"))
  reference <- validate_ggchord_data(sequences, role = "reference")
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
