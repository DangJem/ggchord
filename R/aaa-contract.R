# Standard addresses are independent of drawing geometry. Used by the plot
# boundary and by the field dictionary; optional columns do not imply defaults.
ggchord_schema <- local({
  both <- function(fields) c(fields, paste0(fields, "2"))
  selectors <- both(c("row_id", "instance_id", "panel_path", "facet"))
  links <- c("link_id", selectors, both("strand"), "direction")
  list(
    reference = list(required = c("seq_id", "length"),
      optional = c("domain_type", "topology", "ring_id", "alphabet", "sequence")),
    feature = list(required = c("seq_id", "start", "end"),
      optional = c("strand", "feature_id", "type", "label", "segments")),
    site = list(required = c("seq_id", "pos"),
      optional = c("feature_id", "strand", "label")),
    cut = list(required = c("seq_id", "pos"),
      optional = c("cut_top", "cut_bottom", "cut_status")),
    point_link = list(required = c("seq_id", "pos", "seq_id2", "pos2"),
      optional = links),
    interval_link = list(required = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
      optional = c(links, "identity_pct", "alignment_length", "source_hsp_id",
        both(c("feature_id", "feature_strand", "mapped")))),
    point_signal = list(required = c("seq_id", "pos"),
      optional = c("value", "value_unit")),
    interval_signal = list(required = c("seq_id", "start", "end"),
      optional = c("value", "value_unit")),
    residue = list(required = c("seq_id", "pos", "letter"),
      optional = c("instance_id", "alphabet")),
    grid = list(required = c("seq_id", "pos", "letter"),
      optional = c("instance_id", "row_id", "column", "source_pos", "alphabet", "alignment_id", "is_gap", "domain_type", "strand", "source_scope")),
    alignment = list(required = c("seq_id", "pos", "letter"),
      optional = c("instance_id", "row_id", "column", "source_pos", "alphabet", "alignment_id", "is_gap", "strand", "domain_type", "source_scope")),
    window = list(required = c("instance_id", "seq_id", "start", "end"),
      optional = c("orientation"))
  )
})

# A row describes a role, not a blanket validation rule for arbitrary metadata.
# "absent" refers to an omitted column; "missing" concerns values in that column.
ggchord_field_dictionary <- local({
  field <- function(type, scope, rule, unit = "none", absent = "not supplied",
                    missing = "unknown") {
    list(type = type, scope = scope, rule = rule, unit = unit, absent = absent,
         missing = missing)
  }
  id <- function(scope) field("string", scope, "nonempty identifier")
  pos <- field("numeric", "source", "1..length (cell) or 0..length (point); start <= end", "domain_type")
  cut <- field("exact integer", "source", "0..length", "interbase boundary")
  strand <- field("string", "source", "biological strand; not display orientation")
  spec <- list(
    seq_id = id("reference"), feature_id = id("feature table"), link_id = id("link table"),
    source_hsp_id = id("source HSP"), alignment_id = id("alignment"),
    row_id = id("grid row"), instance_id = id("display instance"), ring_id = id("ring"),
    panel_path = field("string path", "Fusion", "panel names from root"),
    facet = field("named list", "panel", "one scalar per facet key"),
    length = field("numeric", "reference", "positive integer (cell) or positive real (point)", "domain_type"),
    domain_type = field("string", "source", "cell or point", absent = "cell", missing = "reject"),
    topology = field("string", "reference", "linear or circular", absent = "NA"),
    sequence = field("string", "reference", "optional sequence metadata"),
    alphabet = field("string", "source", "symbol alphabet"),
    start = pos, end = pos, pos = pos, source_pos = pos, strand = strand, feature_strand = strand,
    type = field("string", "feature", "classification"),
    label = field("string", "annotation", "display text"),
    segments = field("list", "feature", "ordered component intervals", "domain_type"),
    cut_top = cut, cut_bottom = cut, cut_status = field("string", "cut", "boundary evidence"),
    direction = field("string", "link", "relative traversal"),
    mapped = field("logical", "feature pairing", "endpoint matched"),
    identity_pct = field("numeric", "link", "0..100", "percent"),
    alignment_length = field("exact integer", "link", "positive", "alignment columns"),
    value = field("numeric", "signal", "measurement", "value_unit", "map y or supply Stat",
                  "layer policy"),
    value_unit = field("string", "signal", "nonempty measurement unit"),
    letter = field("string", "cell", "one symbol"),
    column = field("exact integer", "grid", "positive; local unless aligned", "cell"),
    is_gap = field("logical", "cell", "matches missing pos and gap symbol",
                   absent = "derive from letter", missing = "reject"),
    source_scope = field("string", "cell", "position provenance", absent = "source"),
    orientation = field("numeric", "display instance", "1 or -1", absent = "1", missing = "reject")
  )
  rows <- lapply(names(ggchord_schema), function(role) {
    schema <- ggchord_schema[[role]]
    fields <- c(schema$required, schema$optional)
    paired <- role %in% c("point_link", "interval_link")
    base <- sub("2$", "", fields)
    endpoint <- ifelse(paired & paste0(base, "2") %in% fields,
                       ifelse(base == fields, 1L, 2L), 0L)
    rules <- do.call(rbind, lapply(base, function(key) as.data.frame(spec[[key]])))
    rules$absent[fields %in% schema$required] <- "required"
    rules$missing[fields %in% schema$required] <- "reject"
    if (role == "reference") rules$rule[fields == "seq_id"] <- "unique nonempty identifier"
    if (role %in% c("grid", "alignment")) {
      rules$absent[fields == "domain_type"] <- "cell"
      rules$absent[fields == "strand"] <- "+"
      rules$missing[fields == "strand"] <- "reject"
      rules$rule[fields == "strand"] <- "+ or -"
      rules$missing[fields == "pos"] <- if (role == "grid") "declared alignment gap only" else "gap only"
    }
    data.frame(role = role, field = fields, endpoint = endpoint, rules)
  })
  do.call(rbind, rows)
})

# Output envelopes only: stage payloads and raw reader evidence are extensible.
# These names are not additional required input columns.
ggchord_output_schema <- list(
  grid_reserved = c("display_col", "display_row"),
  lineage = c(".source_file", ".source_token", ".source_input", "source_input", ".source_row",
    ".source_line", ".source_record", ".source_feature", "source_rows", "source_row",
    "source_block", "source_segment", "source_members", "source_member_locations"),
  data_report = c("operation", "inputs", "lineage", "issues", "changes", "metadata"),
  stages = c("source", "mapped", "statistic", "position", "geometry"),
  stage_entry = c("panel_path", "layer_id", "data"),
  stage_status = c("layer_id", "stage", "status", "reason", "panel_path"),
  position_query = c("input_row", "source_seq_id", "source_position", "seq_id", "pos",
    "x", "y", "instance_id", "PANEL", "domain_type", "status", "reason", "panel_path", "facet_key"),
  dotplot_query_extra = "axis"
)

ggchord_canonical_classes <- c(
  reference = "ggchord_seq_df",
  feature = "ggchord_feature_df",
  site = "ggchord_site_df",
  cut = "ggchord_cut_df",
  interval_link = "ggchord_link_df",
  point_link = "ggchord_point_link_df",
  residue = "ggchord_residue_df",
  grid = "ggchord_grid_df",
  alignment = "ggchord_grid_df",
  point_signal = "ggchord_signal_df",
  interval_signal = "ggchord_signal_df"
)

ggchord_mark_table <- function(data, role) {
  if (!is.data.frame(data)) return(data)
  cls <- unname(ggchord_canonical_classes[role])
  if (!length(cls) || is.na(cls)) return(data)
  base <- setdiff(class(data), c(unique(unname(ggchord_canonical_classes)), "ggchord_table"))
  class(data) <- c(cls, "ggchord_table", base)
  data
}

ggchord_mark_collection_table <- function(data, collection_role) {
  if (!is.data.frame(data)) return(data)
  role <- switch(collection_role,
    sequences = "reference",
    features = {
      loc <- attr(data, "ggchord_annotation_location", exact = TRUE) %||%
        if ("location_kind" %in% names(data) && length(unique(data$location_kind)) == 1L)
          as.character(data$location_kind[1L])
      if (identical(loc, "cut") || all(c("cut_top", "cut_bottom") %in% names(data))) "cut"
      else if (identical(loc, "site") || ("pos" %in% names(data) && !any(c("start", "end") %in% names(data)))) "site"
      else "feature"
    },
    links = if (all(c("pos", "pos2") %in% names(data)) &&
      !any(c("start", "end", "start2", "end2") %in% names(data))) "point_link" else "interval_link",
    tracks = if (any(c("start", "end") %in% names(data))) "interval_signal" else "point_signal",
    alignments = "grid",
    collection_role)
  ggchord_mark_table(data, role)
}

ggchord_preserve_table_class <- function(out, source) {
  if (!is.data.frame(out) || !inherits(source, "ggchord_table")) return(out)
  keep <- intersect(class(source), c(unique(unname(ggchord_canonical_classes)), "ggchord_table"))
  base <- setdiff(class(out), keep)
  class(out) <- c(keep, base)
  out
}

# A keyed column projection still supports provenance queries. It no longer
# claims the complete canonical role when required columns are projected out.
ggchord_partial_table_class <- function(out) {
  if (!"record_key" %in% names(out)) return(out)
  roles <- names(ggchord_canonical_classes)[ggchord_canonical_classes %in% class(out)]
  complete <- vapply(roles, function(role) {
    all(ggchord_schema[[role]]$required %in% names(out))
  }, logical(1))
  if (length(roles) && !any(complete)) {
    class(out) <- setdiff(class(out), unname(ggchord_canonical_classes[roles]))
  }
  out
}

ggchord_trim_table_attributes <- function(out, template) {
  if (!is.data.frame(out)) return(out)
  ev <- attr(template, "ggchord_evidence", exact = TRUE)
  rep_attr <- attr(template, "ggchord_data_report", exact = TRUE)
  if (!"record_key" %in% names(out) && "record_key" %in% names(template)) {
    # Dropping record_key breaks table-level provenance; downgrade to plain df.
    drop_cls <- c(unique(unname(ggchord_canonical_classes)), "ggchord_table")
    class(out) <- setdiff(class(out), drop_cls)
    attr(out, "ggchord_evidence") <- NULL
    attr(out, "ggchord_data_report") <- NULL
    return(out)
  }
  keep_attrs <- c("ggchord_import", "ggchord_conversion", "ggchord_projection",
    "ggchord_focus", "ggchord_link_report", "ggchord_translation",
    "ggchord_track_focus", "ggchord_annotation_location", "ggchord_gap_chars",
    "ggchord_location_type")
  for (an in keep_attrs) {
    if (is.null(attr(out, an, exact = TRUE)) && !is.null(val <- attr(template, an, exact = TRUE))) {
      attr(out, an) <- val
    }
  }
  if (is.data.frame(ev) && "record_key" %in% names(ev) && "record_key" %in% names(out)) {
    idx <- unique(match(out$record_key, ev$record_key))
    idx <- idx[!is.na(idx)]
    trimmed <- ev[idx, , drop = FALSE]
    rownames(trimmed) <- NULL
    attr(out, "ggchord_evidence") <- trimmed
  }
  if (is.list(rep_attr)) {
    if ("record_key" %in% names(out)) {
      rep_attr$lineage <- ggchord_lineage_rows(rep_attr$lineage, out$record_key)
    }
    if (identical(rep_attr$operation, "focus_ggchord_track")) {
      rep_attr$metadata$output_input_rows <- NULL
    }
    attr(out, "ggchord_data_report") <- rep_attr
  }
  ggchord_partial_table_class(out)
}

ggchord_dplyr_reconstruct <- function(data, template) {
  if (is.data.frame(data) && "record_key" %in% names(data))
    data <- ggchord_preserve_table_class(data, template)
  ggchord_trim_table_attributes(data, template)
}

#' @export
`[.ggchord_table` <- function(x, i, j, drop = if (missing(i)) TRUE else length(j) == 1) {
  out <- NextMethod()
  ggchord_trim_table_attributes(out, x)
}

#' @export
`names<-.ggchord_table` <- function(x, value) {
  had_key <- "record_key" %in% names(x)
  out <- NextMethod()
  if (had_key && !"record_key" %in% value) {
    drop_cls <- c(unique(unname(ggchord_canonical_classes)), "ggchord_table")
    class(out) <- setdiff(class(out), drop_cls)
    attr(out, "ggchord_evidence") <- NULL
    attr(out, "ggchord_data_report") <- NULL
  }
  ggchord_partial_table_class(out)
}
