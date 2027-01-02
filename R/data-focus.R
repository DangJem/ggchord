ggchord_explicit_focus_loci <- function(sequences, loci, expand, caller) {
  if (!is.data.frame(loci)) ggchord_stop(caller, ": loci must be a data frame")
  ggchord_require_columns(loci, c("seq_id", "start", "end", "locus_id"), caller)
  shift <- ggchord_focus_origin_shift(sequences, match(loci$seq_id, sequences$seq_id))
  ggchord_focus_check_coordinates(loci, c("start", "end"), shift, caller)
  if (any(loci$start > loci$end)) ggchord_stop(caller, ": locus endpoints must be ordered")
  out <- ggchord_focus_validate_loci(sequences, loci, expand, caller)
  if (any(shift == 1L &
      (out$.focus_start != floor(out$.focus_start) | out$.focus_end != floor(out$.focus_end))))
    ggchord_stop(caller, ": expanded locus boundaries must be integral source positions")
  out
}

ggchord_focus_link_table <- function(data, sequences, loci, windows, boundary, caller) {
  point <- all(c("pos", "pos2") %in% names(data)) &&
    !any(c("start", "end", "start2", "end2") %in% names(data))
  dom_map <- ggchord_domain_types(sequences, caller)
  if (!"domain_type" %in% names(data) && nrow(data)) {
    data$domain_type <- unname(dom_map[as.character(data$seq_id)])
  }
  if (!"domain_type2" %in% names(data) && nrow(data)) {
    data$domain_type2 <- unname(dom_map[as.character(data$seq_id2)])
  }
  canonical <- as_ggchord_link(data, kind = if (point) "point" else "interval")
  link_ev <- attr(canonical, "ggchord_evidence", exact = TRUE)
  role <- if (point) "point_link" else "interval_link"
  validate_ggchord_data(canonical, role = role, sequences = sequences, action = "error")
  if (point) {
    # Index each endpoint independently. Join only actual window memberships,
    # then gather observations once, including their keyed source evidence.
    pairs <- ggchord_focus_link_window_pairs(canonical$seq_id, canonical$pos, canonical$pos,
      canonical$seq_id2, canonical$pos2, canonical$pos2,
      loci$seq_id, loci$start, loci$end, boundary)
    out <- ggchord_focus_gather(canonical, pairs$input, canonical = TRUE)
    original <- ggchord_focus_source(sequences)
    if (nrow(out)) for (side in c("q", "s")) {
      window <- if (side == "q") pairs$first else pairs$second
      id <- ggchord_endpoint_field(side, "seq_id")
      pos <- ggchord_endpoint_field(side, "pos")
      at <- match(out[[id]], sequences$seq_id)
      shift <- ggchord_focus_origin_shift(sequences, at)
      out[[paste0("source_", id)]] <- out[[paste0("source_", id)]] %||% original$seq_id[at]
      out[[paste0("source_", pos)]] <- out[[paste0("source_", pos)]] %||%
        (out[[pos]] + original$origin[at] - shift)
      out[[id]] <- as.character(loci$locus_id[window])
      out[[pos]] <- out[[pos]] - loci$start[window] + shift
    }
    rownames(out) <- ggchord_focus_row_names(canonical, pairs$input)
    return(ggchord_focus_record_table(out, "focus_ggchord_data", windows,
      source_evidence = link_ev, window_id2 = out$seq_id2))
  }
  # The clipping routine traverses intervals in alignment order. Recreate
  # that order transiently from evidence, then restore ordered coordinates.
  direction <- ggchord_link_orientation(canonical, caller)
  q_negative <- canonical$strand %in% "-"
  s_negative <- canonical$strand2 %in% "-"
  q_negative <- q_negative | (!canonical$strand %in% c("+", "-") &
    canonical$strand2 %in% c("+", "-") & ((direction == "opposite") != s_negative))
  s_negative <- s_negative | (!canonical$strand2 %in% c("+", "-") &
    ((direction == "opposite") != q_negative))
  for (side in c("q", "s")) {
    start <- ggchord_endpoint_field(side, "start")
    end <- ggchord_endpoint_field(side, "end")
    # Preserve the original endpoint order before making a temporary traversal
    # copy. A nested focus already has root coordinates; do not offset twice.
    id <- ggchord_endpoint_field(side, "seq_id")
    at <- match(canonical[[id]], sequences$seq_id)
    origin <- ggchord_focus_source(sequences)$origin[at]
    shift <- ggchord_focus_origin_shift(sequences, at)
    for (field in c(start, end)) {
      prior <- paste0(".source_", field)
      if (is.null(canonical[[prior]])) {
        original <- canonical[[paste0("source_", field)]] %||% canonical[[field]]
        if (is.null(canonical[[paste0("source_", id)]])) original <- original + origin - shift
        canonical[[prior]] <- original
      }
    }
    reverse <- if (side == "q") q_negative else s_negative
    saved <- canonical[[start]][reverse]
    canonical[[start]][reverse] <- canonical[[end]][reverse]
    canonical[[end]][reverse] <- saved
  }
  selected <- ggchord_focus_tables(sequences, ribbon_data = canonical, loci = loci,
    boundary = boundary)$ribbon_data
  clipped <- selected$.alignment_clipped %in% TRUE
  for (column in intersect(c("identity_pct", "alignment_length"), names(selected))) {
    source <- if (column == "alignment_length") ".source_alignment_length" else ".source_identity_pct"
    selected[[paste0("source_", column)]] <- selected[[source]]
    selected[[column]][clipped] <- NA
  }
  selected$coordinate_status <- ifelse(clipped, "estimated", "source")
  for (side in c("q", "s")) for (field in c("seq_id", "start", "end")) {
    prior <- paste0(".source_", ggchord_endpoint_field(side, field))
    if (!is.null(selected[[prior]])) selected[[paste0("source_", ggchord_endpoint_field(side, field))]] <- selected[[prior]]
  }
  out_link <- ggchord_order_link_endpoints(selected, caller)
  ggchord_focus_record_table(out_link, "focus_ggchord_data", windows,
    source_evidence = link_ev, window_id2 = out_link$seq_id2)
}

ggchord_focus_alignment_table <- function(data, sequences, loci, windows, caller) {
  if (!nrow(data)) return(data)
  data <- ggchord_focus_source_records(data, "focus_ggchord_data/alignment")
  aln_ev <- attr(data, "ggchord_evidence", exact = TRUE)
  ggchord_require_columns(data, c("row_id", "column", "seq_id",
    "pos", "is_gap"), caller)
  scope <- data[["source_scope"]]
  if (is.null(scope) || any(!scope %in% "source"))
    ggchord_stop(caller, ": alignment focus requires source_scope = 'source' and explicit source coordinates")
  if (!is.logical(data$is_gap) || anyNA(data$is_gap) ||
      any(data$is_gap != is.na(data$pos)) ||
      anyNA(data$row_id) || anyNA(data$seq_id) ||
      any(!nzchar(as.character(data$row_id))) || any(!nzchar(as.character(data$seq_id))))
    ggchord_stop(caller, ": alignment focus requires consistent gap positions and nonempty row and source IDs")
  ggchord_project_integer(data$column, "column", caller)
  ggchord_project_integer(data$pos[!data$is_gap], "pos", caller)

  previous_loci <- if ("local_position" %in% names(data)) data[["locus_id"]]
  data$alignment_row <- as.character(data[["alignment_row"]] %||% data$row_id)
  if (anyNA(data$alignment_row) || any(!nzchar(data$alignment_row)))
    ggchord_stop(caller, ": alignment_row must contain nonempty IDs")
  if (!is.null(previous_loci) && (anyNA(previous_loci) || any(!nzchar(previous_loci))))
    ggchord_stop(caller, ": focused alignment locus_id must contain nonempty window IDs")
  context <- intersect(c("source_input", ".source_input", "source_block", "alignment_id", "row_id"), names(data))
  if (!is.null(previous_loci)) context <- c(context, "locus_id")
  # Integer codes distinguish tuples without interpreting punctuation in IDs
  # or dropping rows whose optional block metadata is missing.
  codes <- lapply(data[context], function(x) match(x, sort(unique(x), na.last = TRUE, method = "radix")))
  row_key <- do.call(paste, unname(codes))
  if (anyDuplicated(data.frame(row_key, column = data$column)))
    ggchord_stop(caller, ": duplicate alignment cells within a row and source block")

  rows <- list()
  root <- ggchord_focus_source(sequences)
  domains <- data[["domain_type"]]
  prepare <- function(candidates) {
    groups <- split(candidates, row_key[candidates])
    list(rows = candidates, groups = lapply(groups, function(i)
      i[order(data$column[i])]))
  }
  source_rows <- split(seq_len(nrow(data)), as.character(data$seq_id))
  by_source <- if (is.null(previous_loci)) lapply(source_rows, prepare) else
    lapply(source_rows, function(i) lapply(split(i, previous_loci[i]), prepare))
  for (j in seq_len(nrow(loci))) {
    at <- match(loci$seq_id[j], sequences$seq_id)
    lower <- loci$start[j] + root$origin[at] - 1
    upper <- loci$end[j] + root$origin[at] - 1
    source <- by_source[[root$seq_id[at]]]
    if (!is.null(previous_loci)) source <- source[[as.character(loci$seq_id[j])]]
    if (length(source$rows) && ggchord_is_point_domain(sequences$domain_type[at]))
      ggchord_stop(caller, ": character alignments require domain_type = 'cell' source coordinates")
    ggchord_check_declared_domain(domains[source$rows], sequences$domain_type[at] %||% "cell", caller)
    for (rows_for_source in source$groups) {
      gap <- data$is_gap[rows_for_source]
      pos <- data$pos[rows_for_source]
      members <- which(!gap & pos >= lower & pos <= upper)
      if (!length(members)) next
      keep <- seq.int(members[1L], tail(members, 1L))
      keep <- keep[gap[keep] | keep %in% members]
      cells <- data[rows_for_source[keep], , drop = FALSE]
      cells$locus_id <- as.character(loci$locus_id[j])
      cells$local_position <- cells$pos - lower + 1
      rows[[length(rows) + 1L]] <- cells
    }
  }
  ids <- make.unique(vapply(rows, function(cells) as.character(cells$row_id[1L]), character(1)))
  for (i in seq_along(rows)) rows[[i]]$row_id <- ids[i]
  out <- ggchord_rbind_fill(rows) %||% data[0, , drop = FALSE]
  if (!length(rows)) {
    out$locus_id <- character()
    out$local_position <- numeric()
  }
  rownames(out) <- NULL
  ggchord_focus_record_table(out, "focus_ggchord_data", windows,
    source_evidence = aln_ev, window_id = out$locus_id)
}

ggchord_focus_point_annotations <- function(data, sequences, loci, boundary, location) {
  out <- focus_ggchord_track(data, sequences, loci, kind = "point", boundary = boundary)
  if (location == "cut") {
    # Use the immediate hit map, not pre-existing annotation or root row IDs.
    input_rows <- data_report(out, sections = "metadata")$metadata$output_input_rows
    lower <- loci$start[match(out$seq_id, loci$locus_id)] - 1
    upper <- loci$end[match(out$seq_id, loci$locus_id)]
    source_offset <- out$.source_origin - lower - 1
    keep <- rep(TRUE, nrow(out))
    out$source_cut_status <- out$source_cut_status %||% out$cut_status
    clipped_any <- if ("cut_clipped" %in% names(out)) {
      !is.na(out$cut_clipped) & out$cut_clipped
    } else {
      rep(FALSE, nrow(out))
    }
    for (column in ggchord_annotation_cut_columns) {
      original <- paste0("source_", column)
      values <- data[[column]][input_rows]
      out[[original]] <- out[[original]] %||% (values + source_offset)
      outside <- which(!is.na(values) & (values < lower | values > upper))
      if (length(outside)) clipped_any[outside] <- TRUE
      out[[column]] <- values - lower
      out[[column]][outside] <- NA_real_
      if (boundary == "drop") keep[outside] <- FALSE
    }
    out$cut_clipped <- clipped_any
    out$cut_status <- ggchord_annotation_cut_status(out)
    out <- out[keep, , drop = FALSE]
  }
  attr(out, "ggchord_import") <- ggchord_annotation_import(data)
  attr(out, "ggchord_annotation_location") <- location
  as_ggchord_feature(out)
}

#' Crop explicit source windows together with their observation tables
#'
#' Alignment tables require `source_scope = "source"` and explicit source
#' coordinates. Each focused row keeps its original identity in
#' `alignment_row`, its window in `locus_id`, and its original alignment
#' columns, including gaps between retained residues. The output `seq_id`
#' identifies a displayed alignment row. Repeated row IDs are made unique
#' across windows and source blocks. `local_position` contains the position
#' in the window for each retained nongap cell.
#' Site and cut anchors must lie in the selected window. Trimming hides cut
#' boundaries outside the window and preserves their original positions in
#' the source fields.
#' Windows follow their reference coordinate unit. Discrete references use
#' one-based inclusive intervals. Continuous references accept real endpoints
#' and have a local origin of zero and length equal to the endpoint difference.
#' @param x A data collection with a complete reference.
#' @param loci Window table with seq_id, start, end and unique locus_id.
#' @param expand Optional padding in source units.
#' @param boundary Trim overlaps or retain only complete observations.
#' @return A collection of the same class as x in local coordinates.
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
#' bundle <- ggchord_data(seqs, features=list(genes=genes), links=list(matches=links))
#' loci <- data.frame(seq_id=c("A","B"), start=c(50,100), end=c(700,700),
#'                    locus_id=c("A_window","B_window"))
#' local <- focus_ggchord_data(bundle, loci)
#' ggchord(local$sequences, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = local$features$genes
#'   )
focus_ggchord_data <- function(x, loci, expand = 0, boundary = "trim") {

  caller <- "focus_ggchord_data()"
  if (!ggchord_is_data_collection(x)) ggchord_stop(caller, ": expected a data or import collection")
  boundary <- ggchord_match_arg(boundary, c("trim", "drop"))
  sequences <- as_ggchord_seq(x$sequences)
  windows <- ggchord_explicit_focus_loci(sequences, loci, expand, caller)
  window_records <- ggchord_focus_window_records(sequences, windows)
  normalized <- loci
  normalized$start <- windows$.focus_start
  normalized$end <- windows$.focus_end
  out <- x
  seq_ev <- attr(sequences, "ggchord_evidence", exact = TRUE)
  base <- ggchord_focus_tables(sequences, loci = normalized)
  out$sequences <- base$seq_data
  out$sequences$source_seq_id <- out$sequences$.source_seq_id
  out$sequences$source_origin <- out$sequences$.source_origin
  out$sequences$source_length <- out$sequences$.source_length
  at <- match(normalized$seq_id, sequences$seq_id)
  cropped <- normalized$start > ggchord_domain_start(sequences$seq_id[at], sequences) |
    normalized$end < ggchord_domain_end(sequences$seq_id[at], sequences)
  out$sequences$topology[cropped] <- "linear"
  out$sequences$circular[cropped] <- FALSE
  out$sequences <- ggchord_focus_record_table(out$sequences, "focus_ggchord_data", window_records,
    source_evidence = seq_ev)
  lineage <- list()
  for (name in names(out$features)) {
    data <- out$features[[name]]
    dom_map <- ggchord_domain_types(sequences, caller)
    if (!"domain_type" %in% names(data) && nrow(data)) {
      data$domain_type <- unname(dom_map[as.character(data$seq_id)])
    }
    features <- as_ggchord_feature(data)
    location <- ggchord_annotation_location(features, caller = caller)
    role <- if (location == "interval") "feature" else location
    validate_ggchord_data(features, role = role, sequences = sequences, action = "error")
    path <- paste("features", name, sep = "/")
    if (location != "interval") {
      table <- ggchord_focus_point_annotations(features, sequences, normalized, boundary, location)
      out$features[[name]] <- table
      lineage[[path]] <- data_report(table, sections = "lineage")$lineage
      next
    }
    scoped <- ggchord_focus_tables(sequences, feature_data = features,
      loci = normalized, boundary = boundary)
    table <- scoped$feature_data
    table$source_seq_id <- table$.source_seq_id
    table$source_start <- table$.source_start
    table$source_end <- table$.source_end
    attr(table, "ggchord_import") <- ggchord_annotation_import(features)
    feat_ev <- attr(features, "ggchord_evidence", exact = TRUE)
    table <- ggchord_focus_record_table(table, "focus_ggchord_data", window_records,
      source_evidence = feat_ev)
    out$features[[name]] <- table
    lineage[[path]] <- scoped$report
  }
  for (name in names(out$links)) {
    table <- ggchord_focus_link_table(out$links[[name]], sequences, normalized,
      window_records, boundary, caller)
    lineage[[paste("links", name, sep = "/")]] <- list(source_rows = table$.source_row,
      input_rows = nrow(out$links[[name]]), output_rows = nrow(table), estimated = table$coordinate_status)
    out$links[[name]] <- table
  }
  for (name in names(out$tracks)) {
    table <- out$tracks[[name]]
    type <- if (any(c("start", "end") %in% names(table))) "interval" else "point"
    out$tracks[[name]] <- focus_ggchord_track(table, sequences, normalized, type, boundary)
    lineage[[paste("tracks", name, sep = "/")]] <- data_report(out$tracks[[name]])$lineage
  }
  for (name in names(out$alignments)) {
    table <- ggchord_focus_alignment_table(out$alignments[[name]], sequences, normalized, window_records,
      paste0(caller, " alignments/", name))
    lineage[[paste("alignments", name, sep = "/")]] <- list(source_rows = table$.source_row,
      input_rows = nrow(out$alignments[[name]]), output_rows = nrow(table))
    out$alignments[[name]] <- table
  }
  out$sequences <- ggchord_mark_table(out$sequences, "reference")
  for (col_role in c("features", "links", "tracks", "alignments")) {
    out[[col_role]] <- lapply(out[[col_role]], ggchord_mark_collection_table, collection_role = col_role)
  }
  ggchord_attach_data_report(out, "focus_ggchord_data", inputs = data_report(x),
    lineage = lineage, metadata = list(windows = windows, boundary = boundary))
}

#' Crop data and arrange the resulting local references in rows
#' @param x A data collection with a complete reference.
#' @param loci Window table, optionally containing row_id.
#' @param boundary Trim overlaps or retain only complete observations.
#' @param orientation Display orientation (1 or -1) for the local references.
#'   Name values by the resulting locus identifiers, or give one in each
#'   local reference's order. Unspecified loci have orientation 1.
#' @return A list with local data, a sequence layout, and the crop report.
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
#' bundle <- ggchord_data(seqs, features=list(genes=genes))
#' loci <- data.frame(seq_id=c("A","A"), start=c(1,400), end=c(300,700),
#'                    locus_id=c("left","right"), row_id="row1")
#' seg <- segment_ggchord_data(bundle, loci)
#' ggchord(seg$data$sequences, aes(seq_id = seq_id, length = length)) +
#'   geom_gene(
#'     aes(seq_id = seq_id, start = start, end = end, strand = strand),
#'     data = seg$data$features$genes
#'   ) +
#'   seg$layout +
#'   coord_collinear()
segment_ggchord_data <- function(x, loci, boundary = "trim", orientation = 1) {

  data <- focus_ggchord_data(x, loci, boundary = boundary)
  sequences <- data$sequences
  row_id <- loci$row_id %||% loci$locus_id
  windows <- data.frame(seq_id = sequences$seq_id, instance_id = sequences$seq_id,
    start = ggchord_focus_origin_shift(sequences), end = sequences$length, row_id = row_id)
  layout <- layout_sequences(order = sequences$seq_id, orientation = orientation, windows = windows)

  list(data = data, layout = layout, report = list(focus = data_report(data), windows = windows))
}
