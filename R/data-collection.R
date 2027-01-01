# The collection organizes tables without assigning any plot-layer defaults.
ggchord_table_collection <- function(x, name, caller) {
  if (is.data.frame(x)) return(list(main = x))
  if (!is.list(x) || (length(x) && (is.null(names(x)) ||
      anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))) ||
      !all(vapply(x, is.data.frame, logical(1)))) {
    ggchord_stop(caller, ": ", name, " must be a data frame or a list of uniquely named data frames")
  }
  x
}

ggchord_import_collection <- function(sequences, features = list(), links = list(),
                                       tracks = list(), alignments = list(), report) {
  collections <- list(features = features, links = links, tracks = tracks, alignments = alignments)
  report <- c(list(operation = "import"), report)
  indexed <- Map(function(tables, role) {
    lapply(names(tables), function(name) {
      tbl <- ggchord_record_table(tables[[name]], paste("import", role, name, sep = "/"))
      ggchord_mark_collection_table(tbl, role)
    }) |> setNames(names(tables))
  }, collections, names(collections))
  sequences <- ggchord_mark_table(ggchord_record_table(sequences, "import/sequences"), "reference")
  structure(c(list(sequences = sequences), indexed, list(report = report)),
    class = "ggchord_import")
}

#' Organize a set of biological data tables
#'
#' A data collection keeps one complete reference dictionary and independently
#' named observation tables. Choose each table explicitly when drawing.
#'
#' @param sequences Complete reference sequences.
#' @param features Annotation data frame or named list of annotation tables.
#' @param links Point or interval relationship table or named list of such tables.
#' @param tracks Point or interval track table or named list of such tables.
#' @param alignments Character alignment table or named list of alignment tables.
#' @return A ggchord_data collection with a reference and four named table sets.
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
#' d <- ggchord_data(seqs,
#'   features = list(genes = genes), links = list(blast = links))
#' ggchord(d$sequences, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = d$features$genes
#'   ) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = d$links$blast
#'   )
ggchord_data <- function(sequences, features = list(), links = list(),
                          tracks = list(), alignments = list()) {

  caller <- "ggchord_data()"
  sequences <- as_ggchord_seq(sequences)
  collections <- list(features = features, links = links, tracks = tracks, alignments = alignments)
  for (role in names(collections)) {
    collections[[role]] <- ggchord_table_collection(collections[[role]], role, caller)
  }
  x <- structure(c(list(sequences = sequences), collections), class = "ggchord_data")
  # Keep coordinates available for explicit cleaning after collection.
  validate_ggchord_data(x, action = "error", checks = c("schema", "units"))
  for (role in names(collections)) {
    x[[role]] <- lapply(x[[role]], ggchord_mark_collection_table, collection_role = role)
  }
  ggchord_attach_data_report(x, "ggchord_data",
    inputs = list(sequences = data_report(sequences), tables = lapply(collections, names)),
    lineage = lapply(collections, function(tables) lapply(tables, function(table) {
      data_report(table, sections = "lineage")$lineage
    })))
}

ggchord_is_data_collection <- function(x) {
  inherits(x, "ggchord_data") || inherits(x, "ggchord_import")
}

ggchord_compact_report_inputs <- function(inputs) {
  if (!is.list(inputs) || is.data.frame(inputs)) return(inputs)
  if (any(c("operation", "section_status") %in% names(inputs))) {
    out <- list(
      operation = inputs$operation,
      inputs = ggchord_compact_report_inputs(inputs$inputs),
      issues = inputs$issues,
      section_status = inputs$section_status
    )
    if (is.data.frame(inputs$lineage)) {
      out$lineage_rows <- nrow(inputs$lineage)
    } else if (is.atomic(inputs$lineage) && length(inputs$lineage) <= 64L) {
      out$lineage <- inputs$lineage
    }
    if (is.list(inputs$metadata)) {
      meta <- inputs$metadata[setdiff(names(inputs$metadata), c("evidence", "segments", "source_records"))]
      if (is.list(meta$ggchord_conversion)) {
        conv <- meta$ggchord_conversion
        conv$source_conversion <- NULL
        if (length(conv$source_names) > 64L) conv$source_names <- NULL
        meta$ggchord_conversion <- conv
      }
      if (length(meta)) out$metadata <- meta
    }
    return(out)
  }
  lapply(inputs, ggchord_compact_report_inputs)
}

ggchord_attach_data_report <- function(x, operation, inputs = NULL, lineage = NULL,
                                       issues = NULL, changes = NULL, metadata = NULL) {
  x <- ggchord_record_table(x, operation)
  attr(x, "ggchord_data_report") <- list(operation = operation,
    inputs = ggchord_compact_report_inputs(inputs),
    lineage = lineage, issues = issues, changes = changes, metadata = metadata)
  x
}

#' Read the provenance and changes of a data operation
#'
#' @details Prepared records carry a stable `record_key`. For indexed tables,
#'   `metadata$evidence` returns source records in the current table order.
#'   Focused records retain their parent record and effective source window.
#'   A track's `metadata$output_input_rows` indexes the immediate operation
#'   input for each current row; missing observations have missing source
#'   identities. Export the evidence separately when saving observations as CSV.
#' @param x A ggchord data table or collection.
#' @param sections Named report sections to select. NULL returns all sections.
#' @return A report with section-level availability, operation, inputs,
#'   lineage, issues, changes and metadata.
#' @details For link operation results, `lineage` follows the current rows
#'   while `changes` describes the recorded operation. If a summary combines
#'   records with source locations, inspect its `source_member_locations`
#'   table to distinguish members with the same row number in different files.
#'
#'   For BLAST, PAF and BEDPE tables, `.source_input` indexes the files in
#'   a single read. Pair `.source_token` with `.source_line` when combining
#'   separate reads. The token identifies a local normalized path, not file
#'   contents. Keep each original report to map
#'   `metadata$ggchord_import$file_tokens` to `inputs`; binding tables can
#'   discard their attributes. Set `keep_source_file = TRUE` when paths are
#'   needed in the rows.
#' @export
#' @examples
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' selected <- filter_ggchord_links(links, min_identity_pct=95)
#' data_report(selected)
#' data_report(selected, sections=c("changes", "lineage"))
data_report <- function(x, sections = NULL) {

  report_names <- c("operation", "inputs", "lineage", "issues", "changes", "metadata")
  result <- attr(x, "ggchord_data_report")
  if (is.null(result)) {
    provenance <- attributes(x)[intersect(names(attributes(x)),
      c("ggchord_import", "ggchord_conversion", "ggchord_projection", "ggchord_focus",
        "ggchord_link_report", "ggchord_translation"))]
    report <- if (is.list(x) && !is.data.frame(x)) x$report else NULL
    if (is.null(report)) {
      lineage <- if (is.data.frame(x)) {
        fields <- intersect(ggchord_output_schema$lineage, names(x))
        if (length(fields)) x[fields]
      }
      if (length(provenance)) {
        latest <- provenance[[length(provenance)]]
        report <- list(operation = names(provenance)[length(provenance)], lineage = lineage,
          inputs = latest$files %||% latest$source_class, metadata = provenance)
      } else if (!is.null(lineage)) report <- list(lineage = lineage)
    }
    if (!is.null(report)) {
      metadata <- report[setdiff(names(report), report_names)]
      result <- report[intersect(names(report), report_names)]
      if (length(metadata)) result$metadata <- c(result$metadata, metadata)
    }
  }
  requested <- sections %||% report_names
  if (!is.character(requested) || anyNA(requested) || anyDuplicated(requested) ||
      any(!requested %in% report_names)) {
    ggchord_stop("data_report(): sections must name distinct report sections")
  }
  if ("lineage" %in% requested && is.data.frame(x) && isTRUE(result$operation %in%
      c("filter_ggchord_links", "deduplicate_ggchord_links", "summarize_links", "link_ggchord_clusters"))) {
    # Selection and sorting carry the member column, while table attributes
    # describe the operation on the original input.
    result$lineage <- NULL
    if ("source_members" %in% names(x)) {
      fields <- intersect(c("source_members", "source_member_locations", ".source_input",
        ".source_file", ".source_token", ".source_row", ".source_line", ".source_record",
        "source_block", "source_segment"), names(x))
      result$lineage <- data.frame(output_row = seq_len(nrow(x)), x[fields], check.names = FALSE)
    }
  }
  keyed <- is.data.frame(x) && !is.null(x[["record_key"]])
  if (keyed) {
    if ("metadata" %in% requested) {
      result$metadata$evidence <- ggchord_evidence_rows(x)
    } else if ("lineage" %in% requested) {
      ggchord_evidence_indices(x)
    }
    result$lineage <- ggchord_lineage_rows(result$lineage, x$record_key)
    if ("metadata" %in% requested && identical(result$operation, "focus_ggchord_track")) {
      result$metadata$output_input_rows <- result$lineage$input_row
    }
  }
  # Source row indices and segments follow the current annotation rows.
  location <- attr(x, "ggchord_annotation_location", exact = TRUE)
  # A raw search subset carries its input-row selection. Converted annotation
  # tables instead track identities in their current row order.
  need_lineage <- "lineage" %in% requested && (is.null(result$lineage) ||
    !is.null(attr(x, "ggchord_conversion", exact = TRUE)))
  need_segments <- identical(location, "interval") && "metadata" %in% requested
  if (is.data.frame(x) && !is.null(location) &&
      all(c("seq_id", ggchord_annotation_coordinates(location)) %in% names(x)) &&
      (need_lineage || need_segments)) {
    identity <- ggchord_annotation_identity(x, location, caller = "data_report()")
    if (need_lineage) {
      annotation <- ggchord_annotation_lineage(x, identity)
      if (identical(result$operation, "focus_ggchord_track")) {
        annotation$output_row <- result$lineage$output_row
        annotation$input_row <- result$lineage$input_row
      }
      result$lineage <- annotation
    }
    if (need_segments) result$metadata$segments <- ggchord_annotation_segment_index(x, identity)
  }
  if (keyed) {
    if ("lineage" %in% requested) {
      if (is.null(result$lineage)) {
        result$lineage <- data.frame(record_key = x$record_key)
      } else if (is.data.frame(result$lineage) && !"record_key" %in% names(result$lineage) &&
          nrow(result$lineage) == nrow(x)) {
        result$lineage$record_key <- x$record_key
      }
    }
  }
  available <- vapply(setNames(requested, requested), function(section) {
    if (is.null(result[[section]])) "unavailable" else "available"
  }, character(1))
  values <- setNames(lapply(requested, function(section) result[[section]]), requested)
  c(values, list(section_status = available))
}
