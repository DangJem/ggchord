# Relational preparation never infers alignments or concatenates contigs.

ggchord_relation_ids <- function(x, name, caller) {
  if (!is.atomic(x) || is.list(x)) ggchord_stop(caller, ": ", name, " must be an atomic identifier column")
  value <- as.character(x)
  if (anyNA(value) || any(!nzchar(value))) ggchord_stop(caller, ": ", name,
    " must contain non-missing, non-empty identifiers")
  value
}

ggchord_validate_hierarchy_keys <- function(seq_data, genomes, strict = FALSE) {
  caller <- "validate_ggchord_hierarchy()"
  if (!is.logical(strict) || length(strict) != 1L || is.na(strict)) ggchord_stop(
    caller, ": strict must be TRUE or FALSE")
  issues <- list()
  add <- function(table, rows, column, category, severity, message) {
    if (!length(rows)) return(invisible(NULL))
    issues[[length(issues) + 1L]] <<- data.frame(table = table, row = as.integer(rows),
      column = column, category = category, severity = severity, message = message,
      stringsAsFactors = FALSE)
    invisible(NULL)
  }
  check <- function(data, table, required) {
    if (!is.data.frame(data)) {
      add(table, NA_integer_, NA_character_, "not_dataframe", "error", "Input must be a data.frame")
      return(FALSE)
    }
    absent <- setdiff(required, names(data))
    for (name in absent) add(table, NA_integer_, name, "missing_column", "error", "Required key column is absent")
    if (anyDuplicated(names(data))) add(table, NA_integer_, NA_character_,
      "duplicate_column", "error", "Column names must be unique")
    !length(absent) && !anyDuplicated(names(data))
  }
  seq_ok <- check(seq_data, "seq", c("seq_id", "genome"))
  genome_ok <- check(genomes, "genomes", "genome")
  keys <- function(x, table, column, unique_required) {
    if (!is.atomic(x) || is.list(x)) {
      add(table, NA_integer_, column, "invalid_key", "error", "Keys must be an atomic identifier column")
      return(rep(NA_character_, length(x)))
    }
    x <- as.character(x)
    invalid <- is.na(x) | !nzchar(x)
    add(table, which(invalid), column, "missing_key", "error", "Keys must be non-missing and non-empty")
    if (unique_required) {
      duplicate <- !invalid & (duplicated(x) | duplicated(x, fromLast = TRUE))
      add(table, which(duplicate), column, "duplicate_key", "error", "Primary keys must be unique")
    }
    x
  }
  sid <- membership <- genome <- character()
  if (seq_ok) {
    sid <- keys(seq_data$seq_id, "seq", "seq_id", TRUE)
    membership <- keys(seq_data$genome, "seq", "genome", FALSE)
    if (!nrow(seq_data)) add("seq", NA_integer_, "seq_id", "empty", "error", "At least one contig is required")
  }
  if (genome_ok) {
    genome <- keys(genomes$genome, "genomes", "genome", TRUE)
    if (!nrow(genomes)) add("genomes", NA_integer_, "genome", "empty", "error", "At least one genome is required")
  }
  usable <- !is.na(genome) & nzchar(genome) & !duplicated(genome) & !duplicated(genome, fromLast = TRUE)
  contigs <- data.frame(genome = genome[usable], n_contigs = integer(sum(usable)), stringsAsFactors = FALSE)
  sequence_rows <- accvers <- vector("list", nrow(contigs))
  if (seq_ok && genome_ok) {
    missing <- !is.na(membership) & nzchar(membership) & !membership %in% genome[!is.na(genome)]
    add("seq", which(missing), "genome", "unknown_genome", "error", "Genome foreign key is absent from genomes")
    for (i in seq_len(nrow(contigs))) {
      rows <- which(!is.na(membership) & membership == contigs$genome[i])
      sequence_rows[[i]] <- rows
      accvers[[i]] <- sid[rows]
      contigs$n_contigs[i] <- length(rows)
      if (!length(rows)) add("genomes", which(genome == contigs$genome[i]), "genome",
        "orphan_genome", "warning", "Genome has no contigs in seq_data")
    }
  }
  contigs$sequence_rows <- I(sequence_rows)
  contigs$accvers <- I(accvers)
  issue_table <- if (length(issues)) do.call(rbind, issues) else data.frame(
    table = character(), row = integer(), column = character(), category = character(),
    severity = character(), message = character(), stringsAsFactors = FALSE)
  valid <- !any(issue_table$severity == "error")
  if (strict && !valid) ggchord_stop(caller, ": invalid genome/contig relationships; ",
    "run with strict = FALSE to inspect issues (first error: ",
    issue_table$message[which(issue_table$severity == "error")[1L]], ")")
  list(valid = valid, seq_data = seq_data, genomes = genomes, issues = issue_table, contigs = contigs)
}

#' Convert explicit homology-cluster membership to feature links
#'
#' Connects feature intervals belonging to the same declared cluster for
#' explicitly requested sequence pairs. Membership is an input assertion, not
#' an inferred alignment: no identity, alignment length or score is invented.
#' Both sequence and feature identifiers are kept exactly as supplied.
#'
#' The default `paralogs = "drop"` retains only comparisons containing exactly
#' one member on each side. Ambiguous one-to-many/many-to-many comparisons are
#' omitted and reported. `"all"` explicitly requests their Cartesian product.
#' Its total size is checked against `max_links` before any links are expanded.
#' Pair row order and its query/subject roles are retained. Self-pairs and
#' repeated pairs (including the reversed pair) must be resolved by the caller.
#'
#' Feature IDs normally identify one row. If repeated rows deliberately
#' describe one discontinuous feature, `segment_policy = "span"` requires
#' one sequence, one strand, and non-overlapping intervals. The link then
#' anchors the feature's outer genomic bounds; real segments remain in the
#' `segments` and `segments2` list-columns. This span is a feature anchor,
#' never an exon-to-exon alignment, and does not remove intervening sequence.
#' Nested `segments` fields in a single feature row are retained unchanged.
#'
#' Unknown feature IDs in membership are reported and omitted. Malformed
#' identifiers, conflicting cluster assignments, ambiguous repeated features,
#' unsupported origin-crossing intervals and unknown pair sequence IDs stop
#' with an actionable error. Feature IDs not assigned to a cluster are also
#' listed in the report. Negative strands reverse their link endpoints;
#' unknown strands retain increasing coordinates and `orientation_known = FALSE`.
#'
#' @param features Feature data frame with `feature_id`, `seq_id`, `start`,
#'   `end`, and optional `strand`, accepted by [as_ggchord_feature()].
#' @param membership Data frame with `feature_id` and `cluster_id`. A feature
#'   can belong to one cluster; extra columns are retained in the report.
#' @param pairs Data frame with explicit `seq_id` and `seq_id2` comparisons.
#' @param paralogs How to handle multiple members per cluster and sequence:
#'   `"drop"` (default) or explicit `"all"`.
#' @param segment_policy `"error"` (default) rejects repeated feature IDs;
#'   `"span"` explicitly uses a validated discontinuous feature's outer bounds.
#' @param max_links Positive integer upper limit for generated rows, default
#'   10000. Exceeding it stops before Cartesian products are allocated.
#' @return A link table with source members and a data report.
#' @md
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @param unmatched Whether missing or unplaced feature matches form an error or are omitted with a report.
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
#' membership <- data.frame(feature_id=c("g1","g3"), cluster_id="cluster1")
#' pairs <- data.frame(seq_id="A", seq_id2="B")
#' cluster_links <- link_ggchord_clusters(genes, membership, pairs)
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
#'     data = cluster_links
#'   )
link_ggchord_clusters <- function(features, membership, pairs, paralogs = "drop",
    segment_policy = "error", unmatched = "error", max_links = 10000) {

  caller <- "link_ggchord_clusters()"
  feature_data <- features
  paralogs <- ggchord_match_arg(paralogs, c("drop", "all"))
  segment_policy <- ggchord_match_arg(segment_policy, c("error", "span"))
  unmatched <- ggchord_match_arg(unmatched, c("error", "report"))
  if (!is.numeric(max_links) || length(max_links) != 1L || !is.finite(max_links) ||
      max_links < 1 || max_links != floor(max_links)) ggchord_stop(caller, ": max_links must be a positive integer")
  for (input in c("feature_data", "membership", "pairs")) {
    value <- get(input)
    if (!is.data.frame(value) || anyDuplicated(names(value))) ggchord_stop(
      caller, ": ", input, " must be a data.frame with unique column names")
  }
  ggchord_require_columns(feature_data, "feature_id", caller)
  ggchord_require_columns(membership, c("feature_id", "cluster_id"), caller)
  ggchord_require_columns(pairs, c("seq_id", "seq_id2"), caller)
  feature_id <- ggchord_relation_ids(feature_data$feature_id, "feature_id", caller)
  member_id <- ggchord_relation_ids(membership$feature_id, "membership$feature_id", caller)
  cluster_id <- ggchord_relation_ids(membership$cluster_id, "cluster_id", caller)
  qid <- ggchord_relation_ids(pairs$seq_id, "pairs$seq_id", caller)
  sid <- ggchord_relation_ids(pairs$seq_id2, "pairs$seq_id2", caller)
  if (!nrow(pairs)) ggchord_stop(caller, ": request at least one explicit sequence pair")
  if (any(qid == sid)) ggchord_stop(caller, ": pairs must compare distinct sequences")
  conflicts <- vapply(split(cluster_id, member_id), function(id) length(unique(id)) > 1L, logical(1))
  if (any(conflicts)) ggchord_stop(caller, ": a feature belongs to conflicting clusters")
  features <- as_ggchord_feature(feature_data)
  if (any(features$start > features$end)) ggchord_stop(caller,
    ": feature intervals must be ordered; split origin-crossing features explicitly")
  unknown_pair <- setdiff(unique(c(qid, sid)), features$seq_id)
  if (length(unknown_pair)) ggchord_stop(caller, ": pair sequence ID absent from feature_data: ", paste(unknown_pair, collapse = ", "))

  ids <- unique(feature_id)
  groups <- split(seq_along(feature_id), factor(feature_id, levels = ids))
  # Representative geometry needs only coordinates. Selecting these columns
  # once avoids repeatedly subsetting the full record/evidence table.
  coordinates <- features[c("seq_id", "start", "end", "strand")]
  segment_columns <- coordinates[c("start", "end", "strand")]
  representative <- lapply(seq_along(ids), function(i) {
    rows <- groups[[i]]
    nested <- unlist(lapply(rows, function(j) {
      if ("segments" %in% names(features)) list(features$segments[[j]]) else list(NULL)
    }), recursive = FALSE)
    multisegment <- length(rows) > 1L || any(vapply(nested, function(x)
      is.data.frame(x) && nrow(x) > 1L, logical(1)))
    if (multisegment && segment_policy == "error") ggchord_stop(caller,
      ": repeated feature_id '", ids[i], "'; use segment_policy = 'span' only for one discontinuous feature")
    data <- coordinates[rows, , drop = FALSE]
    if (length(unique(data$seq_id)) != 1L || length(unique(data$strand)) != 1L) ggchord_stop(caller,
      ": repeated feature_id '", ids[i], "' must have one sequence and strand")
    ordered <- data[order(data$start, data$end), , drop = FALSE]
    if (nrow(ordered) > 1L && any(ordered$start[-1L] <= head(ordered$end, -1L))) ggchord_stop(caller,
      ": repeated feature_id '", ids[i], "' has overlapping or duplicate segments")
    list(feature_id = ids[i], seq_id = data$seq_id[1L], strand = data$strand[1L],
      start = min(data$start), end = max(data$end), source_rows = rows,
      segments = ggchord_rbind_fill(lapply(seq_along(rows), function(j) {
        if (is.data.frame(nested[[j]]) && nrow(nested[[j]])) nested[[j]]
        else segment_columns[rows[j], , drop = FALSE]
      })))
  })
  names(representative) <- ids
  members <- membership
  # Report columns deliberately use reserved names; reject collisions instead
  # of overwriting user metadata during a relational join.
  reserved <- c(".membership_row", ".feature_rows", ".resolved_accver", ".status")
  if (any(reserved %in% names(members))) ggchord_stop(caller, ": membership contains reserved report columns: ",
    paste(intersect(reserved, names(members)), collapse = ", "))
  member_index <- match(member_id, ids)
  resolved <- !is.na(member_index)
  if (unmatched == "error" && any(!resolved)) ggchord_stop(caller, ": unknown feature ID(s): ",
    paste(unique(member_id[!resolved]), collapse = ", "))
  first_membership <- !duplicated(member_id)
  members$.membership_row <- seq_len(nrow(members))
  members$.status <- ifelse(resolved, "resolved", "unknown_feature")
  members$.resolved_accver <- vapply(member_index, function(index) {
    if (!is.na(index)) representative[[index]]$seq_id else NA_character_
  }, character(1))
  members$.feature_rows <- I(lapply(member_index, function(index) {
    if (!is.na(index)) representative[[index]]$source_rows else integer()
  }))
  clusters <- unique(cluster_id)
  # Membership is a join on sequence and cluster. Index it once while
  # preserving original cluster order and the first membership row.
  cluster_index <- match(cluster_id, clusters)
  by_sequence <- split(which(resolved & first_membership),
    members$.resolved_accver[resolved & first_membership])
  member_indexed <- lapply(by_sequence, function(rows)
    split(rows, cluster_index[rows]))
  comparisons <- list()
  total <- 0
  for (pair_row in seq_len(nrow(pairs))) {
    query_clusters <- member_indexed[[qid[pair_row]]]
    subject_clusters <- member_indexed[[sid[pair_row]]]
    relevant <- sort(unique(as.integer(c(names(query_clusters), names(subject_clusters)))))
    for (index in relevant) {
      cluster <- clusters[index]
      query <- query_clusters[[as.character(index)]] %||% integer()
      subject <- subject_clusters[[as.character(index)]] %||% integer()
      potential <- as.double(length(query)) * as.double(length(subject))
      reason <- if (!length(query) || !length(subject)) "missing_member" else
        if (paralogs == "drop" && (length(query) != 1L || length(subject) != 1L)) "multiple_members" else "retained"
      n_output <- if (reason == "retained") potential else 0
      total <- total + n_output
      if (!is.finite(total) || total > max_links) ggchord_stop(caller,
        ": requested membership expansion exceeds max_links = ", max_links,
        "; restrict pairs/members or raise the limit explicitly")
      comparisons[[length(comparisons) + 1L]] <- list(pair_row = pair_row, cluster_id = cluster,
        query = query, subject = subject, n_query = length(query), n_subject = length(subject),
        n_possible = potential, n_output = n_output, reason = reason)
    }
  }
  retained <- Filter(function(x) x$n_output > 0, comparisons)
  query_rows <- as.integer(unlist(lapply(retained, function(x)
    rep(x$query, each = length(x$subject))), use.names = FALSE))
  subject_rows <- as.integer(unlist(lapply(retained, function(x)
    rep(x$subject, length(x$query))), use.names = FALSE))
  query <- representative[member_index[query_rows]]
  subject <- representative[member_index[subject_rows]]
  field <- function(rows, name) unlist(lapply(rows, `[[`, name), use.names = FALSE)
  strand <- as.character(field(query, "strand"))
  strand2 <- as.character(field(subject, "strand"))
  known <- strand %in% c("+", "-") & strand2 %in% c("+", "-")
  output_count <- vapply(retained, `[[`, numeric(1), "n_output")
  data <- data.frame(seq_id = as.character(field(query, "seq_id")),
    seq_id2 = as.character(field(subject, "seq_id")),
    start = as.numeric(field(query, "start")), end = as.numeric(field(query, "end")),
    start2 = as.numeric(field(subject, "start")), end2 = as.numeric(field(subject, "end")),
    strand = strand, strand2 = strand2, orientation_known = known,
    direction = as.character(ifelse(known, ifelse(strand == strand2, "same", "reverse"), NA_character_)),
    cluster_id = rep(vapply(retained, `[[`, character(1), "cluster_id"), output_count),
    feature_id = as.character(field(query, "feature_id")),
    feature_id2 = as.character(field(subject, "feature_id")),
    .pair_row = rep(vapply(retained, `[[`, integer(1), "pair_row"), output_count),
    .query_membership_row = query_rows, .subject_membership_row = subject_rows,
    stringsAsFactors = FALSE)
  data$.query_feature_rows <- I(unname(lapply(query, `[[`, "source_rows")))
  data$.subject_feature_rows <- I(unname(lapply(subject, `[[`, "source_rows")))
  data$segments <- I(unname(lapply(query, `[[`, "segments")))
  data$segments2 <- I(unname(lapply(subject, `[[`, "segments")))
  pair_rows <- vapply(comparisons, `[[`, integer(1), "pair_row")
  comparison_report <- data.frame(pair_row = pair_rows, seq_id = qid[pair_rows],
    seq_id2 = sid[pair_rows],
    cluster_id = vapply(comparisons, `[[`, character(1), "cluster_id"),
    n_query = vapply(comparisons, `[[`, integer(1), "n_query"),
    n_subject = vapply(comparisons, `[[`, integer(1), "n_subject"),
    n_possible = vapply(comparisons, `[[`, numeric(1), "n_possible"),
    n_output = vapply(comparisons, `[[`, numeric(1), "n_output"),
    reason = vapply(comparisons, `[[`, character(1), "reason"), stringsAsFactors = FALSE)

  data$source_members <- I(Map(function(query, subject) list(query = query, subject = subject),
    data$.query_feature_rows, data$.subject_feature_rows))
  ggchord_attach_data_report(data, "link_ggchord_clusters",
    lineage = data.frame(source_members = data$source_members),
    metadata = list(valid = all(resolved), members = members,
    comparisons = comparison_report, unassigned_feature_ids = setdiff(ids, member_id),
    n_output = nrow(data), paralogs = paralogs, segment_policy = segment_policy,
    source_pairs = pairs, source_features = feature_data,
    source_conversion = attr(features, "ggchord_conversion")))
}
