#' Reference domains and source coordinates
#'
#' Sequence tables carry stable reference IDs, complete positive lengths,
#' coordinate domain types (`"cell"` or `"point"`), and topology (`"linear"`
#' or `"circular"`). Reference lengths are supplied explicitly or derived from
#' declared `start`/`end` bounds or source sequence objects. Discrete `"cell"`
#' domains use one-based closed integer coordinates (`1..length`). Continuous
#' `"point"` domains use finite real coordinates (`0..length` by default, or
#' declared `start..end`, including negative bounds). Cut annotations carry a
#' residue anchor and optional zero-based interbase boundaries (`0..length`).
#' Biological strands and relative alignment direction remain separate from
#' endpoints and display orientation.
#'
#' [ggchord_data()] optionally organizes a reference and named observation
#' tables. Each drawing layer uses its own observation table. [data_report()]
#' retrieves source information and operation results, including the members
#' of aggregated relationships and the original positions of focused windows.
#' Filtering or reordering a link result keeps each row's source members
#' with that row. Merging or bundling an existing summary preserves its
#' identity as a summary, even in a group containing only that row.
#' Annotation reports distinguish original rows, entities and segments.
#' Without a source-backed or supplied identifier, entity keys are local to
#' the input table. Track location tables can describe intervals or points
#' independently of their optional values.
#'
#' [validate_ggchord_data()] reports input issues and [clean_ggchord_data()]
#' applies explicitly chosen repairs. [focus_ggchord_data()] builds new local
#' data coordinates. A layout display window leaves the reference dictionary
#' and source statistics in their original coordinate system.
#'
#' Character alignments use real alignment columns and nullable source
#' positions. A gap consumes a column without occupying a source residue.
#' Restriction cut boundaries are interbase coordinates, from zero to the
#' complete reference length. Source domain metadata records coordinate
#' topology (`domain_type`) and provenance independently of the selected
#' plotting coordinate system.
#'
#' @name ggchord_data_contract
NULL

ggchord_valid_domain_types <- c("cell", "point")

ggchord_is_point_domain <- function(domain_type) {
  if (is.null(domain_type) || !length(domain_type)) return(logical(length(domain_type)))
  !is.na(domain_type) & as.character(domain_type) == "point"
}

# Resolve per-sequence coordinate domain ("cell" or "point"), defaulting to "cell".
# Mixed cell and point sequences are allowed in the same plot.
ggchord_domain_types <- function(seq_data, caller = "ggchord") {
  if (!is.data.frame(seq_data)) return(character())
  ids <- as.character(seq_data$seq_id)
  if (!"domain_type" %in% names(seq_data)) {
    return(setNames(rep("cell", length(ids)), ids))
  }
  dt <- as.character(seq_data$domain_type)
  if (length(dt) != length(ids) || anyNA(dt) || any(!dt %in% ggchord_valid_domain_types)) {
    ggchord_stop(caller, ": domain_type must be 'cell' or 'point'")
  }
  setNames(dt, ids)
}

ggchord_cell_widths <- function(seq_data, caller = "ggchord") {
  dt <- ggchord_domain_types(seq_data, caller)
  setNames(ifelse(dt == "point", 0, 1), names(dt))
}

# Validate optional declared domain_type / domain_type2 columns against per-sequence domains.
ggchord_check_interval_domain <- function(data, domain_map, caller) {
  if (!is.data.frame(data) || !nrow(data) || !length(domain_map)) return(invisible(NULL))
  for (pair in list(c("domain_type", "seq_id"), c("domain_type2", "seq_id2"))) {
    field <- pair[1L]; id_col <- pair[2L]
    if (!field %in% names(data)) next
    declared <- data[[field]]
    if (!is.character(declared) || !is.null(dim(declared)) ||
        any(!is.na(declared) & !declared %in% ggchord_valid_domain_types)) {
      ggchord_stop(caller, ": ", field, " must be 'cell' or 'point'")
    }
    expected <- if (id_col %in% names(data) && !is.null(names(domain_map))) {
      unname(domain_map[as.character(data[[id_col]])])
    } else if (length(domain_map) == 1L) {
      rep(unname(domain_map), nrow(data))
    } else {
      rep(NA_character_, nrow(data))
    }
    mismatch <- !is.na(declared) & !is.na(expected) & declared != expected
    if (any(mismatch)) {
      row <- which(mismatch)[1L]
      ggchord_stop(caller, ": ", field, " ('", declared[row],
        "') disagrees with the reference domain_type ('", expected[row], "') at row ", row)
    }
  }
  invisible(NULL)
}

ggchord_sequence_topologies <- c("linear", "circular")
ggchord_feature_strands <- c("+", "-", "*", ".", "+/-")

ggchord_annotation_locations <- c("interval", "site", "cut")

ggchord_annotation_location <- function(data, location = "auto", caller = "Annotation") {
  location <- ggchord_match_choice(location, c("auto", ggchord_annotation_locations),
    paste0(caller, ": location"))
  declared <- data[["location_kind"]]
  if (!is.null(declared) && (anyNA(declared) ||
      any(!declared %in% ggchord_annotation_locations) || length(unique(declared)) > 1L)) {
    ggchord_stop(caller, ": location_kind must declare one interval, site or cut type per table")
  }
  declared <- if (length(declared)) as.character(declared[1L]) else
    attr(data, "ggchord_annotation_location", exact = TRUE)
  if (location != "auto" && !is.null(declared) && location != declared)
    ggchord_stop(caller, ": location disagrees with the table's location_kind: ", declared)
  interval <- any(c("start", "end") %in% names(data))
  point <- "pos" %in% names(data)
  cut <- any(c("cut_top", "cut_bottom", "cut_status") %in% names(data))
  if (location == "auto" && !is.null(declared)) location <- declared
  if (location == "auto") {
    if (interval && (point || cut)) ggchord_stop(caller,
      ": ambiguous annotation location: interval and site or cut columns coexist; declare location explicitly")
    location <- if (cut) "cut" else if (point) "site" else "interval"
  }
  if (location != "cut" && cut) ggchord_stop(caller,
    ": interbase cut fields require location = 'cut'")
  location
}

ggchord_annotation_coordinates <- function(location) {
  if (location == "interval") c("start", "end") else "pos"
}

# A discrete reference of length L is drawn between interbase boundaries 0 and L.
# Continuous references (e.g. cM) project real coordinates directly in [0, L].
# Project residue coordinates only at the geometry boundary; source tables
# and exported positions retain their original numbering.
ggchord_residue_center <- function(pos, continuous = FALSE) {
  ggchord_cell_edge(pos, "center", continuous = continuous)
}

ggchord_annotation_cut_columns <- c("cut_top", "cut_bottom")

ggchord_interbase_numeric <- function(x) {
  is.numeric(x) || (is.logical(x) && all(is.na(x)))
}

ggchord_invalid_interbase <- function(x) {
  is.nan(x) | (!is.na(x) & (!is.finite(x) | x < 0 | x > 2^53 | x != floor(x)))
}

ggchord_annotation_cut_status <- function(data) {
  top <- data[["cut_top"]] %||% rep(NA_real_, nrow(data))
  bottom <- data[["cut_bottom"]] %||% rep(NA_real_, nrow(data))
  c("unknown", "partial", "complete")[1L + (!is.na(top)) + (!is.na(bottom))]
}

ggchord_annotation_import <- function(data) {
  import <- attr(data, "ggchord_import", exact = TRUE)
  conversion <- attr(data, "ggchord_conversion", exact = TRUE)
  while (is.null(import) && !is.null(conversion)) {
    import <- conversion$source_import
    conversion <- conversion$source_conversion
  }
  import
}

ggchord_annotation_source_files <- function(data) {
  import <- ggchord_annotation_import(data)
  files <- import$annotation_files %||% import$files
  path <- rep(NA_character_, nrow(data))
  input <- data[[".source_input"]]
  if (is.numeric(input) && length(files)) {
    legal <- !is.na(input) & input >= 1 & input <= length(files) & input == floor(input)
    path[legal] <- files[input[legal]]
  } else if (length(files) == 1L) {
    path[] <- files
  }
  supplied <- data[[".source_file"]]
  if (!is.null(supplied)) {
    supplied <- as.character(supplied)
    known <- !is.na(supplied) & nzchar(supplied)
    if (any(known)) {
      distinct <- unique(supplied[known])
      resolved <- normalizePath(distinct, winslash = "/", mustWork = FALSE)
      # Reader metadata already contains absolute paths even if the row's
      # optional path was originally supplied relative to a different folder.
      resolved_rows <- resolved[match(supplied[known], distinct)]
      absolute <- grepl("^(/|[[:alpha:]]:/)", resolved_rows)
      path[known] <- ifelse(absolute | is.na(path[known]), resolved_rows, path[known])
    }
  }
  path
}

ggchord_annotation_key <- function(...) {
  fields <- list(...)
  if (!length(fields[[1L]])) return(character())
  parts <- lapply(fields, function(x) {
    x <- enc2utf8(as.character(x))
    result <- paste0(nchar(x, type = "bytes"), ":", x)
    result[is.na(x)] <- "-:"
    result
  })
  do.call(paste0, parts)
}

ggchord_annotation_identity <- function(data, location, namespace = NULL,
                                        caller = "Annotation") {
  n <- nrow(data)
  source_ref <- data[[".source_seq_id"]] %||% data[["source_seq_id"]]
  original_ref <- as.character(source_ref %||% data$seq_id)
  unresolved_ref <- is.na(original_ref) | !nzchar(original_ref)
  original_ref[unresolved_ref] <- as.character(data$seq_id[unresolved_ref])
  displayed <- !is.null(source_ref) && (".source_origin" %in% names(data) ||
    "source_origin" %in% names(data))
  source_row <- seq_len(n)
  for (column in intersect(c(".source_row", ".source_record", ".source_feature", ".source_line"),
      names(data))) {
    value <- data[[column]]
    supplied <- !is.na(value)
    source_row[supplied] <- value[supplied]
  }
  file <- ggchord_annotation_source_files(data)
  known_namespace <- file
  record <- data[[".source_record"]]
  feature <- data[[".source_feature"]]
  if (!is.null(feature) && !is.null(record)) {
    known <- !is.na(file) & !is.na(record) & !is.na(feature)
    known_namespace[known] <- ggchord_annotation_key(file[known], record[known])
  }
  scope <- known_namespace
  scope[is.na(scope)] <- namespace %||% ""
  id <- id_column <- rep(NA_character_, n)
  preferred <- if (location == "interval") c("feature_id", "site_id") else c("site_id", "feature_id")
  for (column in intersect(c("entity_id", preferred), names(data))) {
    value <- data[[column]]
    if (!is.atomic(value) || !is.null(dim(value))) ggchord_stop(caller,
      ": ", column, " must be an identifier column")
    present <- is.na(id) & !is.na(value) & nzchar(as.character(value))
    id[present] <- as.character(value[present])
    id_column[present] <- column
  }
  key <- ggchord_annotation_key(scope, original_ref, location, id)
  ambiguous <- rep(FALSE, n)
  repeated <- !is.na(id) & (duplicated(key) | duplicated(key, fromLast = TRUE))
  groups <- split(which(repeated), key[repeated])
  gff3 <- identical(ggchord_annotation_import(data)$format, "GFF3")
  for (rows in groups) {
    if (displayed && !anyDuplicated(data.frame(reference = data$seq_id[rows],
        source_row = source_row[rows]))) {
      rows_to_check <- rows[!duplicated(source_row[rows])]
      if (length(rows_to_check) == 1L) next
    } else {
      rows_to_check <- rows
    }
    # Rows remain separate. Establish a common identity only for explicitly
    # declared entities or source-backed, consistent discontinuous GFF3 parts.
    same_parts <- location == "interval" && all(c("start", "end") %in% names(data)) &&
      (all(id_column[rows] == "entity_id") || (gff3 && all(!is.na(file[rows]))))
    if (same_parts) {
      type <- data[["type"]] %||% rep(NA_character_, n)
      strand <- data[["source_strand"]] %||% data[["strand"]] %||% rep(NA_character_, n)
      source <- data[["source"]] %||% rep(NA_character_, n)
      parents <- lapply((data[["parent_ids"]] %||% rep(list(NULL), n))[rows_to_check], function(x) {
        sort(unique(as.character(x)))
      })
      start <- (data[[".source_start"]] %||% data$start)[rows_to_check]
      end <- (data[[".source_end"]] %||% data$end)[rows_to_check]
      order <- order(start, end)
      same_parts <- length(unique(type[rows_to_check])) == 1L && length(unique(strand[rows_to_check])) == 1L &&
        length(unique(source[rows_to_check])) == 1L && length(unique(parents)) == 1L &&
        all(is.finite(start) & is.finite(end) & start <= end) &&
        all(head(end[order], -1L) < tail(start[order], -1L))
    }
    if (!same_parts) ambiguous[rows] <- TRUE
  }
  temporary <- is.na(id) | ambiguous
  if (any(temporary)) {
    row_key <- as.character(source_row[temporary])
    distinct_rows <- ggchord_annotation_key(scope[temporary], data$seq_id[temporary], row_key)
    duplicate_row <- is.na(row_key) | duplicated(distinct_rows) | duplicated(distinct_rows, fromLast = TRUE)
    row_key[duplicate_row] <- ggchord_annotation_key(row_key[duplicate_row], which(temporary)[duplicate_row])
    key[temporary] <- ggchord_annotation_key(scope[temporary], original_ref[temporary], location,
      NA_character_, row_key)
  }
  out <- data.frame(key = key, id = id, id_column = id_column, namespace = known_namespace,
    source_file = file, source_row = source_row, ambiguous = ambiguous, stringsAsFactors = FALSE)
  # An NA record_key produced by row selection is a placeholder. The fallback
  # annotation row number and single-file defaults are not source evidence.
  if (anyNA(data[["record_key"]])) out[is.na(data$record_key), ] <- NA
  out
}

ggchord_annotation_lineage <- function(data, identity) {
  out <- data.frame(annotation_row = seq_len(nrow(data)), entity_key = identity$key,
    entity_id = identity$id, id_column = identity$id_column, ambiguous_id = identity$ambiguous,
    seq_id = data$seq_id, source_file = identity$source_file, source_row = identity$source_row,
    stringsAsFactors = FALSE)
  fields <- intersect(c(".source_input", ".source_record", ".source_feature", ".source_line",
    ".source_row", ".source_seq_id", "source_seq_id", "source_members", "feature_id", "site_id",
    "parent_ids", "phase", "source_start", "source_end", "source_position", "source_cut_top",
    "source_cut_bottom", "source_cut_status"), names(data))
  for (field in fields) out[[field]] <- data[[field]]
  out
}

ggchord_annotation_segment_index <- function(data, identity) {
  nested <- if (is.null(data$segments)) integer() else which(vapply(data$segments, NROW, integer(1)) > 0L)
  plain <- setdiff(seq_len(nrow(data)), nested)
  rows <- function(index) {
    data.frame(entity_key = identity$key[index], annotation_row = index,
      source_file = identity$source_file[index], source_row = identity$source_row[index],
      stringsAsFactors = FALSE)
  }
  basic <- rows(plain)
  basic$start <- data$start[plain]
  basic$end <- data$end[plain]
  basic$strand <- data$strand[plain]
  basic$segment_index <- rep(1L, length(plain))
  if ("phase" %in% names(data)) basic$phase <- data$phase[plain]
  if (length(nested)) {
    specific <- lapply(nested, function(i) {
      parts <- data$segments[[i]]
      out <- rows(rep(i, nrow(parts)))
      for (name in setdiff(names(parts), names(out))) out[[name]] <- parts[[name]]
      out$segment_index <- out$segment_index %||% seq_len(nrow(out))
      if (is.null(out$strand)) out$strand <- rep(data$strand[i], nrow(out))
      out
    })
    basic <- ggchord_rbind_fill(c(list(basic), specific))
    basic <- basic[order(basic$annotation_row), , drop = FALSE]
  }
  # Keep original segment numbers. A separate ordinal connects parts across
  # different source rows when one entity comprises more than one row.
  basic$entity_segment_index <- basic$segment_index
  multiple <- duplicated(identity$key) | duplicated(identity$key, fromLast = TRUE)
  for (entity in split(which(multiple[basic$annotation_row]), basic$entity_key[multiple[basic$annotation_row]])) {
    source <- data.frame(row = basic$source_row[entity], index = basic$segment_index[entity])
    key <- ggchord_annotation_key(source$row, source$index)
    basic$entity_segment_index[entity] <- match(key, unique(key[order(source$row, source$index)]))
  }
  basic
}

# Check declared domain_type against a scalar or per-row expected domain.
ggchord_check_declared_domain <- function(domains, expected, caller, column = "domain_type") {
  domains <- as.character(domains)
  invalid <- which(!is.na(domains) & !domains %in% ggchord_valid_domain_types)
  if (length(invalid)) ggchord_stop(caller, ": ", column, " must be 'cell' or 'point' at row ", invalid[1L])
  if (length(domains) && !is.null(expected)) {
    expected <- rep_len(expected, length(domains))
    mismatch <- which(!is.na(domains) & !is.na(expected) & domains != expected)
    if (length(mismatch)) {
      row <- mismatch[1L]
      ggchord_stop(caller, ": ", column, " (", domains[row], ") disagrees with the expected domain_type (",
        expected[row], ") at row ", row)
    }
  }
  invisible(NULL)
}
