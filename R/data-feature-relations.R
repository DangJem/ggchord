# Offline precomputed feature relationships; never infer pairwise edges from groups.

ggchord_relation_features <- function(data, caller) {
  if (!is.data.frame(data) || !all(c('feature_id', 'seq_id', 'start', 'end') %in% names(data)))
    ggchord_stop(caller, ': feature_data needs feature_id, seq_id, start and end')
  for (key in c('feature_id', 'seq_id')) {
    if (!is.character(data[[key]]) || anyNA(data[[key]]) || any(!nzchar(data[[key]])))
      ggchord_stop(caller, ': feature_data ', key, ' must contain nonempty character IDs')
  }
  if (anyDuplicated(data$feature_id)) ggchord_stop(caller, ': ambiguous duplicate feature_id in feature_data')
  for (key in c('start', 'end')) {
    x <- data[[key]]
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x) | x < 1 | x > 2^53-1 | x != floor(x)))
      ggchord_stop(caller, ': feature_data ', key, ' must contain exact positive source coordinates')
  }
  if (any(data$end < data$start)) ggchord_stop(caller, ': feature_data needs ascending 1-based-inclusive intervals')
  if ('segments' %in% names(data)) {
    # A valid zero-row table has columns but no parts. Keep the parent anchor.
    if (any(vapply(data$segments, NROW, integer(1)) > 0L))
      ggchord_stop(caller, ': segmented features need an explicit contiguous anchor table; bounding spans would fill gaps')
    ggchord_validate_feature_segments(data, caller)
  }
  if ('strand' %in% names(data) &&
      (!is.character(data$strand) || anyNA(data$strand) || any(!data$strand %in% c('+', '-', '.'))))
    ggchord_stop(caller, ': feature_data strand must be +, - or .')
  data
}

#' Read existing feature pairs or group memberships
#'
#' Keep IDs exactly as supplied. A pair can be placed using feature
#' coordinates passed explicitly. Group inputs retain memberships and
#' can be used to construct separately declared comparisons.
#'
#' @param file Local relationship-file paths.
#' @param format `"pairs"`, `"named_groups"`, or `"groups"`.
#' @param features Optional feature table to place exact IDs.
#' @param unmatched `"error"` rejects unknown IDs when features are given.
#'   `"report"` records unplaced observations.
#' @param keep_source_file Whether to include row-level source paths.
#' @return A list with pairs, membership, links$feature_relations and report.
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
#' f <- tempfile(fileext=".txt")
#' writeLines("g1 g3", f)
#' relations <- read_feature_relations(f, features = genes)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = relations$links$feature_relations
#'   )
#' unlink(f)
read_feature_relations <- function(file, format = "pairs", features = NULL,
    unmatched = "error", keep_source_file = FALSE) {

  caller <- "read_feature_relations()"
  format <- ggchord_match_arg(format, c("pairs", "named_groups", "groups"))
  unmatched <- ggchord_match_arg(unmatched, c("error", "report"))
  feature_data <- features
  if (!is.logical(keep_source_file) || length(keep_source_file) != 1L || is.na(keep_source_file))
    ggchord_stop(caller, ': keep_source_file must be TRUE or FALSE')
  paths <- ggchord_resolve_files(file, NULL, 'read_feature_relations')
  if (!is.null(feature_data)) feature_data <- ggchord_relation_features(feature_data, caller)
  pairs <- list(); members <- list(); raw <- list(); records <- list()
  for (input in seq_along(paths)) {
    lines <- ggchord_read_text(paths[input], caller); raw[[input]] <- lines
    kept <- which(nzchar(trimws(lines)) & !grepl('^[[:space:]]*#', lines))
    fields <- strsplit(trimws(lines[kept]), '[[:space:]]+')
    records[[input]] <- list(file = paths[input], lines = kept, fields = fields)
    if (!length(fields)) next
    widths <- lengths(fields)
    row <- seq_along(fields)
    # Assemble each file's records once. Source line and member indices
    # remain tied to the original text, including skipped comment lines.
    provenance <- data.frame(.source_input = rep(input, length(row)),
      .source_record = row, .source_line = kept)
    if (format == 'pairs') {
      bad <- which(!widths %in% c(2L, 3L))
      if (length(bad)) ggchord_stop(caller, ': pairs need 2 or 3 fields in ',
        paths[input], ' at line ', kept[bad[1L]])
      out <- cbind(data.frame(
        feature_id = vapply(fields, `[`, character(1), 1L),
        feature_id2 = vapply(fields, `[`, character(1), 2L),
        source_score = vapply(fields, `[`, character(1), 3L)), provenance)
      pairs[[length(pairs)+1L]] <- ggchord_add_source_file(out, paths[input], keep_source_file)
    } else {
      if (format == 'named_groups') {
        bad <- which(widths < 2L)
        if (length(bad)) ggchord_stop(caller,
          ': named_groups need a group ID and at least one member at line ', kept[bad[1L]])
        group_id <- vapply(fields, `[`, character(1), 1L)
        ids <- lapply(fields, `[`, -1L)
      } else {
        group_id <- rep(NA_character_, length(fields))
        ids <- fields
      }
      counts <- lengths(ids)
      parent <- rep(row, counts)
      out <- cbind(data.frame(group_id = group_id[parent],
        feature_id = unlist(ids, use.names = FALSE),
        .source_group = parent, .source_member = sequence(counts)),
        provenance[parent, , drop = FALSE])
      rownames(out) <- NULL
      members[[length(members)+1L]] <- ggchord_add_source_file(out, paths[input], keep_source_file)
    }
  }
  pair_table <- ggchord_rbind_fill(pairs) %||% data.frame(feature_id = character(),
    feature_id2 = character(), source_score = character(), .source_input = integer(),
    .source_record = integer(), .source_line = integer())
  membership <- ggchord_rbind_fill(members) %||% data.frame(group_id = character(),
    feature_id = character(), .source_group = integer(), .source_member = integer(),
    .source_input = integer(), .source_record = integer(), .source_line = integer())
  ids <- unique(c(pair_table$feature_id, pair_table$feature_id2, membership$feature_id))
  missing <- if (is.null(feature_data)) ids else setdiff(ids, feature_data$feature_id)
  if (!is.null(feature_data) && length(missing) && unmatched == 'error')
    ggchord_stop(caller, ': unmatched feature_id: ', paste(head(missing, 8L), collapse = ', '),
      '; supply exact IDs or use unmatched="report"')
  anchor <- function(ids) {
    index <- match(ids, feature_data$feature_id)
    data.frame(seq_id = if (is.null(feature_data)) rep(NA_character_, length(ids)) else feature_data$seq_id[index],
      start = if (is.null(feature_data)) rep(NA_real_, length(ids)) else feature_data$start[index],
      end = if (is.null(feature_data)) rep(NA_real_, length(ids)) else feature_data$end[index],
      strand = if (is.null(feature_data) || !'strand' %in% names(feature_data)) rep('.', length(ids)) else feature_data$strand[index],
      mapped = !is.na(index))
  }
  q <- anchor(pair_table$feature_id); s <- anchor(pair_table$feature_id2)
  pair_table$mapped <- q$mapped; pair_table$mapped2 <- s$mapped
  links <- cbind(data.frame(seq_id = q$seq_id, seq_id2 = s$seq_id,
    start = q$start, end = q$end, start2 = s$start, end2 = s$end,
    feature_strand = q$strand, feature_strand2 = s$strand,
    orientation_known = rep(FALSE, nrow(pair_table)), direction = rep(NA_character_, nrow(pair_table))), pair_table)
  placed <- q$mapped & s$mapped
  a <- anchor(membership$feature_id)
  membership <- cbind(membership, a)
  list(pairs = pair_table, membership = membership,
    links = list(feature_relations = ggchord_mark_table(links[placed, , drop = FALSE], "interval_link")),
    report = list(format = format, records = records, raw_files = setNames(raw, paths),
      feature_data = feature_data, unmapped_ids = missing, unplaced_pairs = links[!placed, , drop = FALSE],
      coordinates = 'user-declared ascending 1-based-inclusive feature anchors; no source length inferred',
      relationship_semantics = 'original pairs or memberships only; no group expansion or alignment orientation inference'))
}
