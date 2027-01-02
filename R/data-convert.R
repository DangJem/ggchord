# Explicit adapters keep optional interval classes outside the drawing engine.

.ggchord_pkg_ok_cache <- new.env(parent = emptyenv())

ggchord_conversion_require <- function(package, caller) {
  ok <- .ggchord_pkg_ok_cache[[package]]
  if (is.null(ok)) {
    ok <- requireNamespace(package, quietly = TRUE)
    if (ok) .ggchord_pkg_ok_cache[[package]] <- TRUE
  }
  if (!isTRUE(ok)) ggchord_stop(
    caller, ": converting this object requires the optional package '", package,
    "'; install it in your R environment, or supply a data.frame"
  )
}

ggchord_conversion_mapping <- function(mapping, columns, allowed, caller) {
  if (is.null(mapping)) return(setNames(character(), character()))
  if (!is.character(mapping) || is.null(names(mapping)) || anyNA(mapping) ||
      anyNA(names(mapping)) || any(!nzchar(mapping)) || any(!nzchar(names(mapping))) ||
      anyDuplicated(names(mapping)) || any(!names(mapping) %in% allowed)) {
    ggchord_stop(caller, ": columns must be a named character vector from output ",
      "roles to source columns; supported roles: ", paste(allowed, collapse = ", "))
  }
  missing <- setdiff(unname(mapping), columns)
  if (length(missing)) ggchord_stop(caller, ": mapped source column(s) absent: ",
    paste(missing, collapse = ", "))
  mapping
}

ggchord_conversion_append <- function(out, extra, prefix = "metadata_") {
  source_names <- names(extra)
  targets <- character(ncol(extra))
  for (i in seq_along(extra)) {
    source <- source_names[i]
    target <- source
    if (!nzchar(target) || target %in% names(out)) target <- paste0(prefix, source)
    while (target %in% names(out)) target <- paste0(prefix, target)
    out[[target]] <- extra[[i]]
    targets[i] <- target
  }
  map <- data.frame(source = as.character(source_names), output = targets, stringsAsFactors = FALSE)
  list(data = out, map = map)
}

ggchord_conversion_frame <- function(x, mapping, roles, caller) {
  if (anyDuplicated(names(x)) || anyNA(names(x)) || any(!nzchar(names(x)))) {
    ggchord_stop(caller, ": source columns must have unique non-empty names")
  }
  mapping <- ggchord_conversion_mapping(mapping, names(x), roles, caller)
  selected <- setNames(intersect(roles, names(x)), intersect(roles, names(x)))
  selected[names(mapping)] <- mapping
  out <- data.frame(.source_row = x[[".source_row"]] %||% seq_len(nrow(x)))
  for (role in names(selected)) out[[role]] <- x[[selected[[role]]]]
  # Renamed source roles survive under their original metadata names when an
  # explicit mapping replaces them; one source may intentionally map twice.
  extra <- x[setdiff(names(x), c(unname(selected), ".source_row"))]
  appended <- ggchord_conversion_append(out, extra)
  list(data = appended$data,
    map = rbind(data.frame(source = unname(selected), output = names(selected),
      stringsAsFactors = FALSE), appended$map))
}

ggchord_conversion_finish <- function(out, x, map, metadata = NULL) {
  rownames(out) <- NULL
  sequence_info <- NULL
  if (inherits(x, "GRanges") || inherits(x, "GInteractions") || inherits(x, "Seqinfo")) {
    info_source <- if (inherits(x, "GInteractions")) InteractionSet::regions(x) else x
    sequence_info <- as.data.frame(if (inherits(info_source, "Seqinfo")) info_source else
      GenomicRanges::seqinfo(info_source))
  }
  attr(out, "ggchord_conversion") <- list(
    source_class = class(x), coordinate_system = "1-based-inclusive",
    input_rows = if (is.data.frame(x)) nrow(x) else if (inherits(x, "XString")) 1L else length(x),
    output_rows = nrow(out), column_map = map, source_metadata = metadata,
    source_names = if (is.data.frame(x)) rownames(x) else names(x),
    sequence_info = sequence_info,
    source_import = attr(x, "ggchord_import"),
    source_projection = attr(x, "ggchord_projection"),
    source_conversion = attr(x, "ggchord_conversion")
  )
  if (!is.null(ev <- attr(x, "ggchord_evidence", exact = TRUE)))
    attr(out, "ggchord_evidence") <- ev
  ggchord_record_table(out, "conversion")
}

ggchord_conversion_ids <- function(ids, caller) {
  if (!is.atomic(ids) || !is.null(dim(ids)))
    ggchord_stop(caller, ": supply a vector of sequence identifiers")
  ids <- as.character(ids)
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) ggchord_stop(
    caller, ": sequence identifiers must be non-missing and non-empty")
  ids
}

ggchord_conversion_coordinates <- function(out, columns, caller, continuous = FALSE,
    undeclared = FALSE) {
  for (column in columns) {
    value <- out[[column]]
    if (isTRUE(continuous) || isTRUE(undeclared)) {
      if (!is.numeric(value) || !is.null(dim(value)) || any(!is.finite(value))) {
        ggchord_stop(caller, ": ", column, " must contain finite numeric coordinates")
      }
    } else {
      if (!is.numeric(value) || !is.null(dim(value)) || any(!is.finite(value)) ||
          any(value < 1 | value > 2^53 - 1 | value != floor(value))) {
        ggchord_stop(caller, ": ", column, " must contain positive integer ",
          "1-based inclusive coordinates; convert zero-based inputs explicitly")
      }
    }
  }
  invisible(out)
}

# Shared start/end/length resolution for reference tables (used by both
# as_ggchord_seq() and ggchord_reference_table()). Does not add a public origin
# field; derives length from start/end and checks consistency when all three
# are provided. Non-default start is currently open only to domain_type = 'point'.
ggchord_resolve_reference_bounds <- function(out, is_pt, caller) {
  has_start <- "start" %in% names(out)
  has_end <- "end" %in% names(out)
  if (xor(has_start, has_end)) {
    ggchord_stop(caller, ": supply both start and end when specifying reference bounds")
  }
  if (!has_start) return(out)
  st <- out$start
  en <- out$end
  if (!is.numeric(st) || !is.null(dim(st)) || !is.numeric(en) || !is.null(dim(en)) ||
      any(!is.finite(st)) || any(!is.finite(en))) {
    ggchord_stop(caller, ": reference start and end must be finite numeric vectors")
  }
  cell_rows <- !is_pt
  if (any(cell_rows)) {
    if (any(st[cell_rows] != 1)) {
      ggchord_stop(caller, ": non-default start is currently supported only for domain_type = 'point'; cell domains require start = 1")
    }
    if (any(en[cell_rows] < 1 | en[cell_rows] > 2^53 - 1 | en[cell_rows] != floor(en[cell_rows]))) {
      ggchord_stop(caller, ": cell-domain end must be a positive integer")
    }
  }
  if (any(is_pt) && any(st[is_pt] >= en[is_pt])) {
    ggchord_stop(caller, ": point-domain start must be strictly less than end")
  }
  derived <- ifelse(is_pt, en - st, en - st + 1)
  if (!"length" %in% names(out)) {
    out$length <- derived
  } else {
    len <- out$length
    if (!is.numeric(len) || !is.null(dim(len))) {
      ggchord_stop(caller, ": sequence lengths must be a numeric vector")
    }
    known <- !is.na(len)
    if (any(known)) {
      bad_diff <- abs(len[known] - derived[known]) > 1e-10 * pmax(1, abs(derived[known]))
      if (any(bad_diff)) {
        ggchord_stop(caller, ": length disagrees with start/end bounds for: ",
          paste(out$seq_id[known][bad_diff], collapse = ", "))
      }
    }
    out$length[!known] <- derived[!known]
  }
  out
}

ggchord_declare_domain_type <- function(data, domain_type, caller, default = NULL,
                                        paired = FALSE) {
  allowed <- ggchord_valid_domain_types
  dt_first <- NULL
  dt_second <- NULL
  if (!is.null(domain_type)) {
    if (!is.character(domain_type) || !length(domain_type) || anyNA(domain_type) ||
        any(!domain_type %in% allowed))
      ggchord_stop(caller, ": domain_type must be 'cell' or 'point'")
    if (length(domain_type) > 1L) {
      if (is.null(names(domain_type)) || anyNA(names(domain_type)) ||
          any(!nzchar(names(domain_type))) || anyDuplicated(names(domain_type)))
        ggchord_stop(caller, ": per-sequence domain_type must be named by seq_id")
      if (!"seq_id" %in% names(data))
        ggchord_stop(caller, ": named domain_type requires seq_id")
      known_ids <- if (isTRUE(paired) && "seq_id2" %in% names(data)) {
        union(as.character(data$seq_id), as.character(data$seq_id2))
      } else as.character(data$seq_id)
      unknown <- setdiff(names(domain_type), known_ids)
      if (length(unknown))
        ggchord_stop(caller, ": unknown seq_id in domain_type: ", paste(unknown, collapse = ", "))
      dt_first <- unname(domain_type[match(as.character(data$seq_id), names(domain_type))])
      if (isTRUE(paired) && "seq_id2" %in% names(data)) {
        dt_second <- unname(domain_type[match(as.character(data$seq_id2), names(domain_type))])
      }
    } else {
      dt_first <- rep(domain_type, nrow(data))
      if (isTRUE(paired)) dt_second <- dt_first
    }
  }
  apply_col <- function(col_name, supplied) {
    existing <- data[[col_name]]
    if (!is.null(existing)) {
      existing <- as.character(existing)
      ggchord_check_declared_domain(existing, supplied, caller)
    }
    selected <- supplied %||% if (!is.null(default)) rep(default, nrow(data))
    if (!is.null(selected)) {
      if (is.null(existing)) existing <- rep(NA_character_, nrow(data))
      fill <- is.na(existing) & !is.na(selected)
      existing[fill] <- selected[fill]
    }
    if (!is.null(existing) && !is.null(default)) {
      existing[is.na(existing)] <- default
    }
    if (!is.null(existing)) data[[col_name]] <<- existing
  }
  apply_col("domain_type", dt_first)
  if (isTRUE(paired) && (!is.null(dt_second) || "domain_type2" %in% names(data))) {
    apply_col("domain_type2", dt_second)
  }
  data
}

ggchord_validate_feature_segments <- function(data, caller,
    domain_type = data[["domain_type"]] %||% rep("cell", nrow(data))) {
  domain_type <- ifelse(ggchord_is_point_domain(domain_type), "point", "cell")
  if (!is.list(data$segments)) ggchord_stop(caller, ": segments must be a list of interval tables")
  for (i in seq_len(nrow(data))) {
    parts <- data$segments[[i]]
    if (is.null(parts)) next
    if (!is.data.frame(parts)) ggchord_stop(caller, ": segments must be interval tables, row ", i)
    ggchord_require_columns(parts, c("start", "end"), caller)
    ggchord_conversion_coordinates(parts, c("start", "end"), caller,
      continuous = domain_type[i] == "point")
    if ("seq_id" %in% names(parts) && "seq_id" %in% names(data)) {
      if (anyNA(parts$seq_id) || any(as.character(parts$seq_id) != as.character(data$seq_id[i])))
        ggchord_stop(caller, ": segment seq_id disagrees with parent feature seq_id, row ", i)
    }
    if ("domain_type" %in% names(parts)) {
      if (any(!is.na(parts$domain_type) & as.character(parts$domain_type) != domain_type[i]))
        ggchord_stop(caller, ": segment domain_type disagrees with parent feature domain_type, row ", i)
    }
    if ("strand" %in% names(parts) && "strand" %in% names(data) && !is.na(data$strand[i])) {
      if (any(!is.na(parts$strand) & as.character(parts$strand) != as.character(data$strand[i])))
        ggchord_stop(caller, ": segment strand disagrees with parent feature strand, row ", i)
    }
    if (any(parts$start > parts$end | parts$start < data$start[i] | parts$end > data$end[i]))
      ggchord_stop(caller, ": segments must be ordered within their parent interval, row ", i)
  }
}

ggchord_link_endpoint_strand <- function(start, end, strand, caller, field,
                                          directional_order = FALSE) {
  direction <- as.character(strand %||% rep(NA_character_, length(start)))
  if (any(!is.na(direction) & !direction %in% c("+", "-", ".", "*", "?")))
    ggchord_stop(caller, ": invalid ", field)
  descending <- is.finite(start) & is.finite(end) & start > end
  ascending <- is.finite(start) & is.finite(end) & start < end
  if (any(descending & direction %in% "+") ||
      (directional_order && any(ascending & direction %in% "-")))
    ggchord_stop(caller, ": endpoint order conflicts with ", field)
  implicit <- is.na(direction)
  direction[descending & implicit] <- "-"
  direction[ascending & implicit & directional_order] <- "+"
  direction[!direction %in% c("+", "-")] <- "."
  direction
}

ggchord_order_link_endpoints <- function(data, caller, directional_order = FALSE) {
  for (prefix in c("q", "s")) {
    start <- ggchord_endpoint_field(prefix, "start")
    end <- ggchord_endpoint_field(prefix, "end")
    strand <- ggchord_endpoint_field(prefix, "strand")
    before <- data[[start]]
    after <- data[[end]]
    direction <- ggchord_link_endpoint_strand(before, after, data[[strand]], caller, strand,
      directional_order)
    for (field in c(start, end)) {
      original <- paste0("source_", field)
      if (!original %in% names(data)) data[[original]] <- data[[field]]
    }
    data[[start]] <- pmin(before, after)
    data[[end]] <- pmax(before, after)
    data[[strand]] <- direction
  }
  data
}

ggchord_conversion_ranges <- function(x, caller) {
  ggchord_conversion_require("GenomicRanges", caller)
  ggchord_conversion_require("S4Vectors", caller)
  out <- data.frame(
    seq_id = as.character(GenomicRanges::seqnames(x)),
    start = as.numeric(GenomicRanges::start(x)),
    end = as.numeric(GenomicRanges::end(x)),
    strand = as.character(GenomicRanges::strand(x)),
    .source_row = seq_along(x), stringsAsFactors = FALSE
  )
  if (any(out$end < out$start)) ggchord_stop(
    caller, ": zero-width source intervals cannot be drawn as genomic features or links")
  out$directionality <- unname(c("+" = "forward", "-" = "reverse", "*" = "none")[out$strand])
  if (!is.null(names(x))) out$.source_name <- names(x)
  extras <- as.data.frame(S4Vectors::mcols(x), stringsAsFactors = FALSE)
  appended <- ggchord_conversion_append(out, extras)
  list(data = appended$data, map = appended$map,
    metadata = S4Vectors::metadata(x))
}

ggchord_conversion_seqinfo <- function(x, caller) {
  if (!inherits(x, "Seqinfo")) ggchord_conversion_require("GenomicRanges", caller)
  info <- if (inherits(x, "Seqinfo")) x else GenomicRanges::seqinfo(x)
  # as.data.frame(Seqinfo) is the public class method and works with both the
  # current standalone Seqinfo package and earlier GenomeInfoDb ownership.
  info <- as.data.frame(info)
  if (!"seqlengths" %in% names(info)) ggchord_stop(
    caller, ": sequence information does not expose seqlengths")
  sequence_names <- if ("seqnames" %in% names(info)) as.character(info$seqnames) else rownames(info)
  out <- data.frame(seq_id = sequence_names, length = as.numeric(info$seqlengths),
    stringsAsFactors = FALSE)
  if ("isCircular" %in% names(info)) out$circular <- info$isCircular
  if ("genome" %in% names(info)) out$genome <- info$genome
  out
}

#' Adapt a complete reference dictionary
#'
#' A reference dictionary has one row per stable reference ID, with a complete
#' positive length (or explicit `start`/`end` bounds) and a coordinate domain
#' (`"cell"` or `"point"`). For `"point"` domains, `start` and `end` may span
#' arbitrary finite real intervals (including negative coordinates), with
#' `length = end - start`. For `"cell"` domains, `start` must be `1` and
#' `length = end - start + 1`. When `length`, `start`, and `end` are all
#' supplied, consistency is strictly checked. Optional sequence and feature
#' range classes supply their declared whole-reference lengths. Observation
#' endpoints cannot establish a full sequence length.
#'
#' @param x A reference data frame, named length vector, or supported
#'   `Seqinfo`, `GRanges`, `GInteractions` or Biostrings sequence object.
#' @param columns Named mapping from canonical roles to data-frame fields,
#'   such as `c(seq_id = "chrom", length = "size")`.
#' @param lengths Named positive integral lengths. They may fill missing
#'   dictionary values and must agree with known lengths.
#' @param alphabet Alphabet of a named character vector or a table with `sequence`
#'   (`DNA`, `RNA` or `AA`). Validate letters and count complete ungapped sequences.
#' @param ids Explicit reference IDs for unnamed input. Established source
#'   IDs retain their original identity.
#' @param domain_type Coordinate domain type: `"cell"` (1-based inclusive discrete
#'   cells, default) or `"point"` (0-based continuous real positions). The input
#'   declaration takes precedence over the documented default of `"cell"`.
#'   Explicit declarations must agree.
#' @param topology `"linear"`, `"circular"`, or a named configuration by
#'   reference ID. Absent source topology defaults to linear.
#' @return An ordinary data frame with `seq_id`, `length`, `domain_type`,
#'   and `topology`. [data_report()] records source metadata and defaults.
#' @export
#' @examples
#' raw <- data.frame(chrom = c("A", "B"), size = c(1000, 800))
#' ref <- as_ggchord_seq(raw, columns = c(seq_id = "chrom", length = "size"),
#'                        domain_type = "cell")
#' ggchord(ref, aes(seq_id = seq_id, length = length)) + geom_seq()
as_ggchord_seq <- function(x, columns = NULL, lengths = NULL, ids = NULL,
                           domain_type = NULL, topology = NULL, alphabet = NULL) {

  caller <- "as_ggchord_seq()"
  map <- data.frame(source = character(), output = character(), stringsAsFactors = FALSE)
  metadata <- NULL
  sequence_object <- inherits(x, "XStringSet") || inherits(x, "XString")
  if (!is.null(alphabet) && !is.character(x) && !is.data.frame(x))
    ggchord_stop(caller, ": alphabet applies to raw character vectors or tables")
  if (is.numeric(x) && is.null(dim(x))) {
    if (!is.null(columns)) ggchord_stop(caller, ": columns are only for data-frame inputs")
    vector_ids <- names(x) %||% ids
    if (is.null(vector_ids) || length(vector_ids) != length(x))
      ggchord_stop(caller, ": provide one reference ID per length")
    x <- data.frame(seq_id = vector_ids, length = unname(x))
  }
  if (is.character(x) && is.null(dim(x))) {
    if (is.null(alphabet) || !is.null(columns)) ggchord_stop(caller,
      ": supply alphabet for raw named sequences; columns applies only to tables")
    declared <- names(x) %||% ids
    if (is.null(declared) || length(declared) != length(x))
      ggchord_stop(caller, ": supply one seq_id per sequence")
    x <- data.frame(seq_id = declared, sequence = unname(x), stringsAsFactors = FALSE)
  }
  if (is.data.frame(x)) {
    converted <- ggchord_conversion_frame(x, columns, c("seq_id", "length", "start", "end",
      "domain_type", "sequence", "topology", "circular", "source_seq_id", "source_origin",
      "source_length"), caller)
    out <- converted$data; map <- converted$map
    if (!"seq_id" %in% names(out) && !is.null(ids) && length(ids) == nrow(out)) out$seq_id <- ids
    ggchord_require_columns(out, "seq_id", caller)
    if (!is.null(alphabet)) {
      alphabet <- ggchord_match_choice(alphabet, c("DNA", "RNA", "AA"), "alphabet")
      ggchord_require_columns(out, c("seq_id", "sequence"), caller)
      observed <- lengths(ggchord_character_records(out, alphabet, caller), use.names = FALSE)
      if ("length" %in% names(out) && any(!is.na(out$length) & out$length != observed))
        ggchord_stop(caller, ": length disagrees with the complete sequence strings")
      out$length <- observed
      out$alphabet <- rep(alphabet, nrow(out))
      if (!is.null(domain_type) && any(domain_type != "cell"))
        ggchord_stop(caller, ": sequence strings with alphabet require domain_type = 'cell'")
      domain_type <- "cell"
    }
    if (!"length" %in% names(out)) out$length <- rep(NA_real_, nrow(out))
  } else {
    if (!is.null(columns)) ggchord_stop(caller, ": columns are for data-frame inputs")
    if (sequence_object) {
      ggchord_conversion_require("Biostrings", caller)
      count <- if (inherits(x, "XString")) 1L else length(x)
      if (!count) ggchord_stop(caller, ": sequence input must contain at least one sequence")
      source_ids <- if (inherits(x, "XString")) NULL else names(x)
      if (is.null(ids)) ids <- source_ids
      if (is.null(ids) || !is.character(ids) || length(ids) != count ||
          anyNA(ids) || any(!nzchar(ids))) ggchord_stop(caller,
        ": unnamed sequence objects require one explicit nonempty ids value per sequence")
      if (!is.null(source_ids)) {
        known <- !is.na(source_ids) & nzchar(source_ids)
        if (any(source_ids[known] != ids[known])) ggchord_stop(caller,
          ": ids disagree with existing source sequence names; identifiers are not renamed")
      }
      strings <- unname(as.character(x))
      if (any(grepl("[-.]", strings)))
        ggchord_stop(caller, ": aligned strings contain gaps; prepare an alignment first")
      native_alphabet <- if (inherits(x, c("AAString", "AAStringSet"))) "AA" else
        if (inherits(x, c("DNAString", "DNAStringSet"))) "DNA" else
          if (inherits(x, c("RNAString", "RNAStringSet"))) "RNA" else NA_character_
      out <- data.frame(seq_id = ids, length = as.numeric(nchar(strings)),
        domain_type = rep("cell", count),
        alphabet = rep(native_alphabet, count),
        .source_row = seq_len(count), stringsAsFactors = FALSE)
      if (inherits(x, "Annotated")) metadata <- S4Vectors::metadata(x)
      if (inherits(x, "XStringSet")) {
        appended <- ggchord_conversion_append(out,
          as.data.frame(S4Vectors::mcols(x), stringsAsFactors = FALSE))
        out <- appended$data; map <- appended$map
      }
    } else if (inherits(x, "GInteractions")) {
      ggchord_conversion_require("InteractionSet", caller)
      first <- InteractionSet::anchors(x, type = "first", id = FALSE)
      second <- InteractionSet::anchors(x, type = "second", id = FALSE)
      used <- unique(c(as.character(GenomicRanges::seqnames(first)),
        as.character(GenomicRanges::seqnames(second))))
      out <- ggchord_conversion_seqinfo(InteractionSet::regions(x), caller)
      out <- out[match(used, out$seq_id), , drop = FALSE]
      metadata <- S4Vectors::metadata(x)
    } else if (inherits(x, "GRanges") || inherits(x, "Seqinfo")) {
      out <- ggchord_conversion_seqinfo(x, caller)
      if (inherits(x, "GRanges")) {
        used <- unique(as.character(GenomicRanges::seqnames(x)))
        out <- out[match(used, out$seq_id), , drop = FALSE]
      }
      metadata <- if (inherits(x, "GRanges")) S4Vectors::metadata(x) else NULL
    } else ggchord_stop(caller, ": x must be lengths, a data frame, or a supported sequence object")
  }
  if (!nrow(out)) ggchord_stop(caller, ": at least one reference is required")
  if (!is.null(ids)) {
    if (!is.character(ids) || length(ids) != nrow(out) || anyNA(ids) || any(!nzchar(ids)))
      ggchord_stop(caller, ": ids must provide one nonempty ID per reference")
    known <- !is.na(out$seq_id) & nzchar(out$seq_id)
    if (any(out$seq_id[known] != ids[known])) ggchord_stop(caller, ": ids cannot replace source IDs")
    out$seq_id <- ids
  }
  out$seq_id <- ggchord_conversion_ids(out$seq_id, caller)
  if (anyDuplicated(out$seq_id)) ggchord_stop(caller, ": every sequence ID must occur once")
  if (!is.numeric(out$length) || !is.null(dim(out$length)))
    ggchord_stop(caller, ": sequence lengths must be a numeric vector")
  default_domain <- if (is.null(domain_type)) {
    if (is.null(out$domain_type)) out$seq_id else out$seq_id[is.na(out$domain_type)]
  } else character()
  out <- ggchord_declare_domain_type(out, domain_type, caller, default = "cell")
  is_pt <- ggchord_is_point_domain(out$domain_type)
  out <- ggchord_resolve_reference_bounds(out, is_pt, caller)
  if (!is.null(lengths)) {
    if (!is.numeric(lengths) || is.null(names(lengths)) || anyNA(names(lengths)) ||
        any(!nzchar(names(lengths))) || anyDuplicated(names(lengths)) ||
        any(!names(lengths) %in% out$seq_id)) {
      ggchord_stop(caller, ": lengths must be a named numeric vector matching sequence IDs")
    }
    l_idx <- match(names(lengths), out$seq_id)
    l_pt <- is_pt[l_idx]
    bad_len <- ifelse(l_pt, !is.finite(lengths) | lengths <= 0,
      !is.finite(lengths) | lengths < 1 | lengths != floor(lengths))
    if (any(bad_len)) {
      ggchord_stop(caller, ": lengths must contain valid positive lengths for each domain_type")
    }
    supplied <- lengths[match(out$seq_id, names(lengths))]
    conflict <- is.finite(out$length) & !is.na(supplied) & out$length != supplied
    if (any(conflict)) ggchord_stop(caller, ": explicit lengths disagree with source lengths for: ",
      paste(out$seq_id[conflict], collapse = ", "))
    fill <- is.na(out$length) & !is.na(supplied)
    out$length[fill] <- supplied[fill]
  }
  bad <- ifelse(
    is_pt,
    !is.finite(out$length) | out$length <= 0,
    !is.finite(out$length) | out$length < 1 | out$length > 2^53 - 1 | out$length != floor(out$length)
  )
  if (any(bad)) {
    ggchord_stop(caller, ": unknown or invalid full sequence lengths for: ",
      paste(out$seq_id[bad], collapse = ", "),
      "; set source seqlengths or supply lengths = c(seq_id = ...); ",
      "feature endpoints are not full sequence lengths")
  }
  known_topology <- out$topology
  if (is.null(known_topology)) known_topology <- rep(NA_character_, nrow(out))
  if (!is.null(out$circular)) {
    if (!is.logical(out$circular)) ggchord_stop(caller, ": circular must be logical")
    circular_topology <- ifelse(out$circular, "circular", "linear")
    conflict <- !is.na(known_topology) & !is.na(circular_topology) & known_topology != circular_topology
    if (any(conflict)) ggchord_stop(caller, ": circular and topology disagree")
    known_topology[is.na(known_topology)] <- circular_topology[is.na(known_topology)]
  }
  if (!is.null(topology)) {
    if (!is.character(topology) || any(!topology %in% ggchord_sequence_topologies))
      ggchord_stop(caller, ": topology must be 'linear' or 'circular'")
    if (!is.null(names(topology))) {
      if (anyDuplicated(names(topology)) || any(!names(topology) %in% out$seq_id))
        ggchord_stop(caller, ": topology keys must be unique reference IDs")
      topology <- unname(topology[out$seq_id])
    } else if (length(topology) != 1L) {
      ggchord_stop(caller, ": use a scalar topology or values named by reference ID")
    }
    topology <- rep_len(topology, nrow(out))
    if (any(!is.na(known_topology) & !is.na(topology) & known_topology != topology))
      ggchord_stop(caller, ": topology disagrees with the source")
    known_topology[is.na(known_topology)] <- topology[is.na(known_topology)]
  }
  default_topology <- is.na(known_topology)
  known_topology[default_topology] <- "linear"
  if (any(!known_topology %in% ggchord_sequence_topologies))
    ggchord_stop(caller, ": topology must be 'linear' or 'circular'")
  out$topology <- as.character(known_topology)
  out$circular <- out$topology == "circular"
  out <- ggchord_conversion_finish(out, x, map, metadata)
  attr(out, "ggchord_conversion")$defaults <- list(domain_type = if (length(default_domain))
    setNames(rep("cell", length(default_domain)), default_domain),
    topology = out$seq_id[default_topology])
  ggchord_mark_table(out, "reference")
}

#' Adapt sequence annotations
#'
#' Intervals use one-based closed coordinates. Sites use a one-based residue
#' position. Cuts use a residue anchor and interbase boundaries, where zero
#' is before the first residue. Missing cut boundaries retain a `cut_status`
#' of `"partial"` or `"unknown"`. A `segments` list can record discontinuous
#' intervals without filling gaps in their parent range.
#' Repeated IDs remain separate input rows. The data report records entity
#' identity, original source rows and the segment index. `entity_id` takes
#' precedence over `feature_id` or `site_id` when provided. Temporary keys are
#' local to the input table.
#'
#' @param x A data frame or `GRanges` object.
#' @param columns Named mapping from canonical roles to input column names.
#' @param domain_type Optional coordinate domain (`"cell"` or `"point"`). An
#'   existing declaration must agree. Undeclared observation domains are
#'   resolved against the reference at plot time.
#' @param location_type Optional source cell position, `"start"`, `"center"` or
#'   `"end"`. Supply two values to declare interval endpoints independently.
#'   The declaration does not change source cell numbers.
#' @return A feature data frame with `seq_id`, `location_kind`, the location's
#'   coordinate fields, strand and source metadata. Use [data_report()] for provenance.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   domain_type = "cell", topology = "linear"
#' )
#'
#' raw <- data.frame(chrom = "A", begin = 100, finish = 240, direction = "+")
#' features <- as_ggchord_feature(raw, columns = c(
#'   seq_id = "chrom", start = "begin", end = "finish", strand = "direction"))
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_feature(aes(seq_id = seq_id, start = start, end = end), data = features)
#'
#' as_ggchord_feature(data.frame(seq_id = "A", pos = 120), location_type = "center")
as_ggchord_feature <- function(x, columns = NULL, domain_type = NULL, location_type = NULL) {

  caller <- "as_ggchord_feature()"
  metadata <- NULL
  if (is.data.frame(x)) {
    roles <- c("seq_id", "start", "end", "pos", "cut_top", "cut_bottom", "cut_status",
      "location_kind", "strand", "directionality", "entity_id", "feature_id", "site_id",
      "parent_ids", "type", "label", "anno", "feature_color", "display_priority", "segments",
      "domain_type")
    converted <- ggchord_conversion_frame(x, columns, roles, caller)
  } else if (inherits(x, "GRanges")) {
    if (!is.null(columns)) ggchord_stop(caller, ": columns is for data-frame inputs")
    converted <- ggchord_conversion_ranges(x, caller)
    metadata <- converted$metadata
  } else ggchord_stop(caller, ": x must be a data.frame or GRanges")
  out <- converted$data
  attr(out, "ggchord_annotation_location") <- attr(x, "ggchord_annotation_location", exact = TRUE)
  location <- ggchord_annotation_location(out, "auto", caller)
  out <- ggchord_declare_domain_type(out, domain_type, caller, default = if (location == "cut") "cell")
  has_dom <- !is.null(out$domain_type)
  is_pt <- if (has_dom) ggchord_is_point_domain(out$domain_type) else logical(nrow(out))
  if (!is.null(location_type)) {
    declared <- ggchord_location_type(location_type, location == "interval")
    attr(out, "ggchord_location_type") <- declared
  }
  fields <- ggchord_annotation_coordinates(location)
  ggchord_require_columns(out, c("seq_id", fields), caller)
  out$seq_id <- ggchord_conversion_ids(out$seq_id, caller)
  if (!has_dom) {
    # Domain undeclared at conversion time: enforce finite numeric coordinates
    # and domain-independent invariants; full reference bounds are checked at
    # plot or validation time.
    ggchord_conversion_coordinates(out, fields, caller, undeclared = TRUE)
  } else if (any(is_pt) && any(!is_pt)) {
    ggchord_conversion_coordinates(out[is_pt, , drop = FALSE], fields, caller, continuous = TRUE)
    ggchord_conversion_coordinates(out[!is_pt, , drop = FALSE], fields, caller, continuous = FALSE)
  } else {
    ggchord_conversion_coordinates(out, fields, caller, continuous = all(is_pt) && length(is_pt) > 0L)
  }
  if (location == "interval") {
    if (any(out$start > out$end)) ggchord_stop(caller,
      ": start must not exceed end; use segments for discontinuous or circular-origin intervals")
    if ("segments" %in% names(out)) {
      seg_dom <- if (has_dom) out$domain_type else rep("point", nrow(out))
      ggchord_validate_feature_segments(out, caller, domain_type = seg_dom)
    }
  }
  if (location == "cut") {
    for (column in ggchord_annotation_cut_columns) {
      value <- out[[column]] %||% rep(NA_real_, nrow(out))
      if (!ggchord_interbase_numeric(value) || any(ggchord_invalid_interbase(value)))
        ggchord_stop(caller, ": ", column, " must contain nonnegative integral interbase positions or NA")
      out[[column]] <- if (is.logical(value)) as.numeric(value) else value
    }
    status <- ggchord_annotation_cut_status(out)
    if ("cut_status" %in% names(out) && any(is.na(out$cut_status) | out$cut_status != status))
      ggchord_stop(caller, ": cut_status must agree with the known interbase positions")
    out$cut_status <- status
  }
  strand <- if ("strand" %in% names(out)) as.character(out$strand) else NULL
  expected <- if ("directionality" %in% names(out)) ggchord_direction_strand(out$directionality) else NULL
  if (anyNA(expected)) {
    ggchord_stop(caller, ": directionality must be forward, reverse, bidirectional or none")
  }
  if (is.null(strand)) strand <- expected %||% rep(".", nrow(out))
  if (any(!is.na(strand) & !strand %in% ggchord_feature_strands)) {
    ggchord_stop(caller, ": strand must be '+', '-', '*', '.', or '+/-'")
  }
  source_strand <- out$source_strand %||% strand
  strand[is.na(strand) | strand == "*"] <- "."
  if (!is.null(expected) && any(strand != expected)) {
    ggchord_stop(caller, ": strand and directionality describe conflicting directions")
  }
  out$strand <- strand
  out$directionality <- unname(c("+" = "forward", "-" = "reverse", "." = "none", "+/-" = "bidirectional")[strand])
  map <- converted$map
  out$source_strand <- source_strand
  map <- rbind(map, data.frame(source = "strand", output = "source_strand",
    stringsAsFactors = FALSE))
  out$location_kind <- rep(location, nrow(out))
  attr(out, "ggchord_annotation_location") <- location
  if (location == "cut") ggchord_check_declared_domain(out$domain_type, "cell", caller)
  out <- ggchord_conversion_finish(out, x, map, metadata)
  conversion <- attr(out, "ggchord_conversion")
  all_pt <- length(is_pt) > 0L && all(is_pt)
  conversion$coordinate_system <- if (all_pt) {
    switch(location, interval = "0-based-continuous-interval", site = "0-based-continuous-point")
  } else if (any(is_pt)) {
    "mixed-cell-and-point"
  } else switch(location, interval = "1-based-inclusive",
    site = "1-based-residue", cut = c(pos = "1-based-residue", cut_top = "0-based-interbase",
      cut_bottom = "0-based-interbase"))
  conversion$source_row_declared <- is.data.frame(x) && !is.null(x[[".source_row"]]) &&
    !identical(conversion$source_conversion$source_row_declared, FALSE)
  attr(out, "ggchord_conversion") <- conversion
  # Check identity field types now. The row-aligned report is generated from
  # the current rows on request, including after filtering or reordering.
  for (column in intersect(c("entity_id", "feature_id", "site_id"), names(out))) {
    if (!is.atomic(out[[column]]) || !is.null(dim(out[[column]])))
      ggchord_stop(caller, ": ", column, " must be an identifier column")
  }
  out <- ggchord_mark_table(out, if (location == "interval") "feature" else location)
  ggchord_attach_data_report(out, "as_ggchord_feature", inputs = data_report(x),
    metadata = list(location = location, ggchord_conversion = conversion))
}

#' Adapt point or interval relationships
#'
#' Query and subject roles and biological direction evidence are kept
#' separate. Interval endpoints are ordered within each reference, and
#' original endpoint order is retained as source metadata. Equal endpoints
#' carry no direction evidence of their own.
#'
#' @param x Data frame, or a `GInteractions` object for interval links.
#' @param columns Named mapping from canonical roles to input fields.
#' @param kind `"interval"` consumes start/end and start2/end2.
#'   `"point"` consumes pos and pos2. Both require seq_id and seq_id2.
#' @param domain_type Optional coordinate domain (`"cell"` or `"point"`).
#' @return A point or interval relationship table and conversion provenance.
#' @param location_type,location_type2 Optional cell anchors for the two endpoints.
#' @export
#' @examples
#' seqs <- data.frame(
#'   seq_id = c("A", "B"), length = c(1000, 800),
#'   topology = "linear"
#' )
#'
#' links <- data.frame(
#'   seq_id = "A", seq_id2 = "B", start = c(100, 400),
#'   end = c(240, 620), start2 = c(150, 450), end2 = c(290, 650),
#'   strand = "+", strand2 = c("+", "-"),
#'   identity_pct = c(98, 90), link_id = c("l1", "l2")
#' )
#'
#' paired <- as_ggchord_link(links, kind = "interval")
#' ggchord(seqs, aes(seq_id = seq_id, length = length)) +
#'   geom_link_ribbon(
#'     aes(seq_id = seq_id, start = start, end = end,
#'         seq_id2 = seq_id2, start2 = start2, end2 = end2,
#'         strand = strand, strand2 = strand2),
#'     data = paired
#'   )
as_ggchord_link <- function(x, columns = NULL, kind = "interval", domain_type = NULL,
    location_type = NULL, location_type2 = NULL) {

  caller <- "as_ggchord_link()"
  kind <- ggchord_match_arg(kind, c("interval", "point"))
  endpoints <- if (kind == "interval") c("start", "end", "start2", "end2") else c("pos", "pos2")
  required <- c("seq_id", "seq_id2", endpoints)
  metadata <- NULL
  if (is.data.frame(x)) {
    converted <- ggchord_conversion_frame(x, columns,
      c(required, "strand", "strand2", "identity_pct", "alignment_length", "direction", "orientation_known",
        "link_id", "ref_length", "ref_length2", "domain_type", "domain_type2", "segments", "segments2"), caller)
    out <- converted$data; map <- converted$map
  } else if (inherits(x, "GInteractions")) {
    if (kind == "point") ggchord_stop(caller, ": provide explicit point endpoints for kind = 'point'")
    if (!is.null(columns)) ggchord_stop(caller, ": columns are for data-frame inputs")
    ggchord_conversion_require("InteractionSet", caller)
    first <- InteractionSet::anchors(x, type = "first", id = FALSE)
    second <- InteractionSet::anchors(x, type = "second", id = FALSE)
    query <- ggchord_conversion_ranges(first, caller)$data
    subject <- ggchord_conversion_ranges(second, caller)$data
    # Keep numeric coordinates even when an interaction subset has no rows.
    orient <- function(anchor, first, last) {
      reverse <- anchor$strand == "-"
      replace(anchor[[first]], reverse, anchor[[last]][reverse])
    }
    out <- data.frame(seq_id = query$seq_id, seq_id2 = subject$seq_id,
      start = orient(query, "start", "end"),
      end = orient(query, "end", "start"),
      start2 = orient(subject, "start", "end"),
      end2 = orient(subject, "end", "start"),
      strand = query$strand, strand2 = subject$strand,
      .source_row = seq_along(x),
      .query_anchor = InteractionSet::anchors(x, type = "first", id = TRUE),
      .subject_anchor = InteractionSet::anchors(x, type = "second", id = TRUE),
      stringsAsFactors = FALSE)
    out$orientation_known <- out$strand %in% c("+", "-") & out$strand2 %in% c("+", "-")
    out$direction <- rep(NA_character_, nrow(out))
    known <- out$orientation_known
    out$direction[known] <- c("reverse", "same")[1L +
      (out$strand[known] == out$strand2[known])]
    if (!is.null(names(x))) out$.source_name <- names(x)
    map <- data.frame(source = character(), output = character(), stringsAsFactors = FALSE)
    anchor_roles <- c("seq_id", "start", "end", "strand", ".source_row")
    for (pair in list(list(data = query, prefix = "query_"),
        list(data = subject, prefix = "subject_"))) {
      extra <- pair$data[setdiff(names(pair$data), anchor_roles)]
      names(extra) <- paste0(pair$prefix, names(extra))
      appended <- ggchord_conversion_append(out, extra)
      out <- appended$data; map <- rbind(map, appended$map)
    }
    appended <- ggchord_conversion_append(out,
      as.data.frame(S4Vectors::mcols(x), stringsAsFactors = FALSE))
    out <- appended$data; map <- rbind(map, appended$map)
    metadata <- S4Vectors::metadata(x)
  } else ggchord_stop(caller, ": x must be a data.frame or GInteractions")
  ggchord_require_columns(out, required, caller)
  out$seq_id <- ggchord_conversion_ids(out$seq_id, caller)
  out$seq_id2 <- ggchord_conversion_ids(out$seq_id2, caller)
  out <- ggchord_declare_domain_type(out, domain_type, caller, paired = TRUE)
  has_dom1 <- !is.null(out[["domain_type"]])
  has_dom2 <- "domain_type2" %in% names(out)
  pt1 <- if (has_dom1) ggchord_is_point_domain(out[["domain_type"]]) else logical(nrow(out))
  pt2 <- if (has_dom2) ggchord_is_point_domain(out[["domain_type2"]]) else pt1
  ep1 <- if (kind == "interval") c("start", "end") else "pos"
  ep2 <- if (kind == "interval") c("start2", "end2") else "pos2"
  for (pair in list(list(ep = ep1, pt = pt1, declared = has_dom1),
                    list(ep = ep2, pt = pt2, declared = has_dom2 || has_dom1))) {
    if (!isTRUE(pair$declared)) {
      ggchord_conversion_coordinates(out, pair$ep, caller, undeclared = TRUE)
    } else if (any(pair$pt) && any(!pair$pt)) {
      ggchord_conversion_coordinates(out[pair$pt, , drop = FALSE], pair$ep, caller, continuous = TRUE)
      ggchord_conversion_coordinates(out[!pair$pt, , drop = FALSE], pair$ep, caller, continuous = FALSE)
    } else {
      ggchord_conversion_coordinates(out, pair$ep, caller, continuous = length(pair$pt) > 0L && all(pair$pt))
    }
  }
  if (kind == "interval") out <- ggchord_order_link_endpoints(out, caller)
  ggchord_link_orientation(out, caller)
  out <- ggchord_conversion_finish(out, x, map, metadata)
  if (!is.null(location_type) || !is.null(location_type2)) {
    attr(out, "ggchord_link_address_type") <- list(
      first = ggchord_location_type(location_type, kind == "interval"),
      second = ggchord_location_type(location_type2 %||% location_type, kind == "interval"))
  }
  ggchord_mark_table(out, if (kind == "point") "point_link" else "interval_link")
}
