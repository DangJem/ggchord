# Common-feature database access and deterministic sequence matching.

ggchord_normalize_sequence_input <- function(sequence, caller) {
  if (is.data.frame(sequence)) {
    ggchord_require_columns(sequence, c("seq_id", "sequence"), caller)
    if ("alphabet" %in% names(sequence) && any(as.character(sequence$alphabet) == "AA", na.rm = TRUE))
      ggchord_stop(caller, ": DNA sequence input is required; alphabet is 'AA'")
    ids <- as.character(sequence$seq_id)
    seqs <- as.character(sequence$sequence)
  } else if (is.character(sequence) && length(sequence)) {
    seqs <- as.character(sequence)
    ids <- names(sequence)
    if (is.null(ids)) {
      ids <- if (length(seqs) == 1L) "sequence" else
        paste0("sequence_", seq_along(seqs))
    }
    missing_ids <- is.na(ids) | !nzchar(ids)
    ids[missing_ids] <- paste0("sequence_", which(missing_ids))
  } else {
    ggchord_stop(caller, ": invalid sequence input")
  }
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    ggchord_stop(caller, ": sequence IDs must be non-empty and unique")
  }
  seqs <- toupper(gsub("[[:space:]]", "", seqs))
  if (anyNA(seqs) || any(!nzchar(seqs)) ||
      any(!grepl("^[ACGTRYSWKMBDHVN]+$", seqs))) {
    ggchord_stop(caller, ": invalid DNA symbols")
  }
  list(ids = ids, sequences = seqs)
}

ggchord_builtin_common_features <- function() {
  if (!exists("ggchord_common_feature_database", inherits = TRUE)) {
    ggchord_stop(
      "The internal common-feature database is missing; reinstall ggchord"
    )
  }
  get("ggchord_common_feature_database", inherits = TRUE)
}

ggchord_common_database <- function(database) {
  if (is.null(database)) return(ggchord_builtin_common_features())
  if (is.data.frame(database)) {
    x <- as.data.frame(database, stringsAsFactors = FALSE)
    n <- nrow(x)
    name_col <- intersect(c("name", "anno", "feature_name"), names(x))[1L]
    dna_col <- intersect(c(
      "reference_dna", "sequence", "dna_sequence",
      "reference_dna_feature_5to3"
    ), names(x))[1L]
    if (is.na(name_col) || is.na(dna_col)) {
      ggchord_stop(
        "find_common_features(): a custom data frame needs a name/anno and ",
        "sequence/reference_dna column"
      )
    }
    if (!"common_feature_id" %in% names(x)) {
      id_col <- intersect(c("feature_id", "id"), names(x))[1L]
      x$common_feature_id <- if (is.na(id_col)) {
        sprintf("custom_feature_%04d", seq_len(nrow(x)))
      } else as.character(x[[id_col]])
    }
    x$name <- as.character(x[[name_col]])
    if (!"type" %in% names(x)) x$type <- rep("misc_feature", n)
    if (!"directionality_label" %in% names(x)) {
      strand_col <- intersect(c("strand", "directionality"), names(x))[1L]
      x$directionality_label <- if (is.na(strand_col)) rep("forward", n) else
        ifelse(x[[strand_col]] == "-", "reverse",
          ifelse(x[[strand_col]] %in% c(".", "0", "nondirectional"),
            "nondirectional", "forward"))
    }
    x$reference_dna_feature_5to3 <- as.character(x[[dna_col]])
    if (!"reference_protein" %in% names(x)) x$reference_protein <- rep(NA_character_, n)
    if (!"detectionMode" %in% names(x)) x$detectionMode <- rep(NA_character_, n)
    if (!"geneticCode" %in% names(x)) x$geneticCode <- rep(NA_integer_, n)
    segments <- data.frame(
      feature_id = x$common_feature_id,
      segment_index = rep(1L, n), segment_type = rep("standard", n), start = rep(1L, n),
      end = nchar(x$reference_dna_feature_5to3),
      length_bp = nchar(x$reference_dna_feature_5to3), translated = rep(FALSE, n),
      segment_name = rep(NA_character_, n),
      dna_sequence_top_strand = x$reference_dna_feature_5to3,
      stringsAsFactors = FALSE
    )
    return(list(
      metadata = list(
        database_id = "custom", database_version = "custom",
        source_workbook_sha256 = NA_character_
      ),
      features = x, segments = segments,
      qualifiers = data.frame(), qualifier_links = data.frame(),
      feature_type_summary = data.frame(), search_indexes = list()
    ))
  }
  if (!is.list(database) ||
      !all(c("metadata", "features", "segments") %in% names(database))) {
    ggchord_stop(
      "find_common_features(): database must be a normalized database list ",
      "or a custom data frame"
    )
  }
  database
}

ggchord_common_feature_columns <- function(features) {
  if (!"common_feature_id" %in% names(features)) {
    features$common_feature_id <- as.character(features$feature_id)
  }
  if (!"name" %in% names(features) && "anno" %in% names(features)) {
    features$name <- as.character(features$anno)
  }
  features
}

ggchord_common_source_sequence_map <- function(database) {
  if (!"source_sequences" %in% names(database) ||
      !is.data.frame(database$source_sequences) ||
      !all(c("source_sequence_id", "sequence") %in%
        names(database$source_sequences))) return(character())
  setNames(as.character(database$source_sequences$sequence),
    as.character(database$source_sequences$source_sequence_id))
}

ggchord_common_pattern_parts <- function(segments,
                                         source_sequences = character()) {
  segments <- segments[order(segments$segment_index), , drop = FALSE]
  if ("dna_sequence_top_strand" %in% names(segments)) {
    dna <- as.character(segments$dna_sequence_top_strand)
  } else if (all(c("source_sequence_id", "start_1based_inclusive",
      "end_1based_inclusive") %in% names(segments))) {
    dna <- mapply(function(source_sequence_id, start, end, type) {
      if (type == "gap") return("")
      sequence <- unname(source_sequences[as.character(source_sequence_id)])
      if (!length(sequence) || is.na(sequence)) return(NA_character_)
      substr(sequence, as.integer(start), as.integer(end))
    }, segments$source_sequence_id, segments$start_1based_inclusive,
      segments$end_1based_inclusive, segments$segment_type,
      USE.NAMES = FALSE)
  } else {
    dna <- rep(NA_character_, nrow(segments))
  }
  dna <- toupper(gsub("[[:space:]]", "", dna))
  dna[is.na(dna)] <- ""
  length_bp <- as.integer(segments$length_bp)
  length_bp[is.na(length_bp)] <- nchar(dna[is.na(length_bp)])
  data.frame(
    segment_index = as.integer(segments$segment_index),
    segment_type = as.character(segments$segment_type),
    length_bp = length_bp, dna = dna,
    segment_name = if ("segment_name" %in% names(segments))
      as.character(segments$segment_name) else NA_character_,
    color = if ("color" %in% names(segments))
      as.character(segments$color) else NA_character_,
    translated = if ("translated" %in% names(segments))
      as.logical(segments$translated) else FALSE,
    stringsAsFactors = FALSE
  )
}

ggchord_common_runtime_features <- function(features, split_segments,
                                             qualifiers,
                                             source_sequences) {
  ids <- as.character(features$common_feature_id)
  parts <- lapply(ids, function(id) {
    rows <- split_segments[[id]]
    if (is.null(rows)) return(data.frame())
    ggchord_common_pattern_parts(rows, source_sequences)
  })
  if (!"reference_dna_feature_5to3" %in% names(features)) {
    features$reference_dna_feature_5to3 <- vapply(seq_along(parts), function(i) {
      rows <- parts[[i]]
      if (!nrow(rows)) return(NA_character_)
      dna <- paste0(rows$dna[rows$segment_type != "gap"], collapse = "")
      directionality <- tolower(as.character(
        features$directionality_label[i] %||% "forward"))
      if (identical(directionality, "reverse"))
        ggchord_reverse_complement(dna) else dna
    }, character(1))
  }
  if (!"segment_colors" %in% names(features)) {
    features$segment_colors <- vapply(parts, function(rows) {
      if (!nrow(rows)) return(NA_character_)
      colors <- as.character(rows$color)
      colors[is.na(colors)] <- ""
      value <- paste(colors, collapse = ",")
      if (nzchar(gsub(",", "", value, fixed = TRUE))) value else NA_character_
    }, character(1))
  }
  if (!"translated_any" %in% names(features)) {
    features$translated_any <- vapply(parts, function(rows) {
      nrow(rows) && any(!is.na(rows$translated) & rows$translated)
    }, logical(1))
  }
  if (!"reference_protein" %in% names(features)) {
    features$reference_protein <- NA_character_
  }
  if (is.data.frame(qualifiers) && nrow(qualifiers) &&
      "qualifier_name" %in% names(qualifiers)) {
    qualifier_id <- intersect(c("common_feature_id", "feature_id"),
      names(qualifiers))[1L]
    value_column <- intersect(c("text", "value_text", "value_display"),
      names(qualifiers))[1L]
    if (!is.na(qualifier_id) && !is.na(value_column)) {
      translation <- qualifiers[
        qualifiers$qualifier_name == "translation", , drop = FALSE]
      if (nrow(translation)) {
        translation <- translation[order(translation[[qualifier_id]],
          translation$value_index), , drop = FALSE]
        first <- !duplicated(translation[[qualifier_id]])
        protein <- setNames(as.character(translation[[value_column]][first]),
          as.character(translation[[qualifier_id]][first]))
        hit <- match(ids, names(protein))
        fill <- !is.na(hit) & (is.na(features$reference_protein) |
          !nzchar(features$reference_protein))
        features$reference_protein[fill] <- unname(protein[hit[fill]])
      }
    }
  }
  features
}

ggchord_common_regex <- function(parts, reverse = FALSE) {
  if (reverse) {
    parts <- parts[nrow(parts):1L, , drop = FALSE]
    fixed <- parts$segment_type != "gap"
    parts$dna[fixed] <- vapply(
      parts$dna[fixed], ggchord_reverse_complement, character(1)
    )
  }
  paste0(vapply(seq_len(nrow(parts)), function(i) {
    if (parts$segment_type[i] == "gap") {
      paste0("[ACGT]{", parts$length_bp[i], "}")
    } else ggchord_iupac_regex(parts$dna[i])
  }, character(1)), collapse = "")
}

ggchord_overlapping_regex_starts <- function(pattern, target, max_start) {
  hit <- gregexpr(paste0("(?=", pattern, ")"), target, perl = TRUE)[[1L]]
  if (length(hit) == 1L && hit[1L] < 0L) return(integer())
  hit[hit <= max_start]
}

ggchord_protein_match_starts <- function(query, target) {
  width <- nchar(query)
  last <- nchar(target) - width + 1L
  if (!width || last < 1L) return(integer())
  # A short literal anchor avoids the regex compiler's pattern-size limit
  # for long proteins. Check the full word in bounded batches.
  anchor <- substr(query, 1L, min(64L, width))
  hits <- ggchord_overlapping_regex_starts(paste0("\\Q", anchor, "\\E"), target, last)
  if (width <= nchar(anchor) || !length(hits)) return(hits)
  keep <- logical(length(hits))
  batch <- max(1L, floor(2^20 / width))
  for (first in seq.int(1L, length(hits), by = batch)) {
    at <- seq.int(first, min(first + batch - 1L, length(hits)))
    keep[at] <- substring(target, hits[at], hits[at] + width - 1L) == query
  }
  hits[keep]
}

ggchord_wrap_position <- function(x, length, circular) {
  if (circular) ((x - 1) %% length) + 1 else x
}

ggchord_common_target_segments <- function(parts, hit, seq_length,
                                            reverse, circular) {
  offsets <- cumsum(c(0L, head(parts$length_bp, -1L)))
  if (!reverse) {
    starts <- hit + offsets
    ends <- starts + parts$length_bp - 1L
  } else {
    span <- sum(parts$length_bp)
    starts <- hit + span - offsets - parts$length_bp
    ends <- starts + parts$length_bp - 1L
  }
  data.frame(
    segment_index = parts$segment_index,
    segment_type = parts$segment_type,
    start = ggchord_wrap_position(starts, seq_length, circular),
    end = ggchord_wrap_position(ends, seq_length, circular),
    length_bp = parts$length_bp,
    translated = parts$translated,
    segment_name = parts$segment_name,
    color = parts$color,
    stringsAsFactors = FALSE
  )
}

ggchord_common_strand <- function(directionality, observed) {
  directionality <- tolower(directionality %||% "forward")
  if (directionality == "nondirectional") return(".")
  if (directionality == "bidirectional") return("+/-")
  if (directionality == "reverse") {
    return(if (observed == "+") "-" else "+")
  }
  observed
}

ggchord_common_candidate <- function(seq_id, feature, method, start, end,
                                     strand, cross_origin, segments,
                                     identity = 1, coverage = 1,
                                     metadata = list()) {
  id <- as.character(feature$common_feature_id)
  db_id <- as.character(metadata$database_id %||% "ggchord-common-features")
  db_version <- as.character(metadata$database_version %||%
    metadata$export_version %||% NA_character_)
  source_sha <- as.character(metadata$source_workbook_sha256 %||% NA_character_)
  feature_fill <- if ("segment_colors" %in% names(feature)) {
    strsplit(as.character(feature$segment_colors)[1L], ",", fixed = TRUE)[[1L]][1L]
  } else NA_character_
  no_colour <- !is.na(feature_fill) &&
    tolower(trimws(feature_fill)) == "nocolor"
  if (!is.na(feature_fill) && tolower(feature_fill) == "nocolor") {
    feature_fill <- "#FFFFFF"
  }
  if (is.na(feature_fill) || !nzchar(feature_fill)) feature_fill <- "#B8BDC3"
  feature_label_colour <- ggchord_contrast_colour(feature_fill)
  feature_class <- ggchord_feature_classes(feature$type)
  # Curated records may provide a type-aware geometry hint. The generic geom
  # still honours explicit feature_shape values and user scales first.
  feature_type <- tolower(as.character(feature$type))
  feature_shape <- if (isTRUE(no_colour)) {
    "capped_line"
  } else if (strand == ".") {
    "block"
  } else if (feature_type %in% c("primer_bind", "protein_bind")) {
    shape_spec("arrow_block", head_length = 1)
  } else "arrow_block"
  data.frame(
    seq_id = seq_id,
    start = as.integer(start), end = as.integer(end), strand = strand,
    cross_origin = isTRUE(cross_origin),
    type = as.character(feature$type), anno = as.character(feature$name),
    feature_color = feature_fill, feature_label_colour = feature_label_colour,
    feature_class = feature_class, feature_shape = feature_shape,
    common_feature_id = id,
    match_id = paste(seq_id, id, strand, start, end, method, sep = ":"),
    match_method = method, identity = as.numeric(identity),
    coverage = as.numeric(coverage),
    confidence = if (method == "protein_approx") {
      if (identity >= .97 && coverage >= .95) "high" else "medium"
    } else "high",
    segment_count = as.integer(nrow(segments)),
    segments = I(list(segments)), database_id = db_id,
    database_version = db_version, source_sha256 = source_sha,
    stringsAsFactors = FALSE
  )
}

ggchord_common_reference_candidates <- function(target, seq_id, database,
                                                 types = NULL,
                                                 features = NULL) {
  if (!all(c("reference_sequences", "reference_features") %in%
      names(database))) return(list())
  sequence_rows <- database$reference_sequences[
    database$reference_sequences$sequence == target, , drop = FALSE]
  if (!nrow(sequence_rows)) return(list())
  reference_ids <- sequence_rows$reference_id
  annotations <- database$reference_features[
    database$reference_features$reference_id %in% reference_ids, , drop = FALSE]
  if (!is.null(types)) {
    annotations <- annotations[tolower(annotations$type) %in%
      tolower(types), , drop = FALSE]
  }
  if (!is.null(features)) {
    annotations <- annotations[
      tolower(annotations$name) %in% tolower(features) |
        annotations$common_feature_id %in% features, , drop = FALSE]
  }
  if (!nrow(annotations)) return(list())
  lapply(seq_len(nrow(annotations)), function(i) {
    annotation <- annotations[i, , drop = FALSE]
    feature <- data.frame(
      common_feature_id = annotation$common_feature_id,
      name = annotation$name, type = annotation$type,
      segment_colors = annotation$color, stringsAsFactors = FALSE
    )
    candidate <- ggchord_common_candidate(
      seq_id, feature, "reference_exact", annotation$start, annotation$end,
      annotation$strand, annotation$start > annotation$end,
      annotation$segments[[1L]], metadata = database$metadata
    )
    candidate$cleavage_arrows <- if (
        "cleavage_arrows" %in% names(annotation)) {
      I(list(annotation$cleavage_arrows[[1L]]))
    } else I(list(numeric()))
    source_row <- sequence_rows[
      match(annotation$reference_id, sequence_rows$reference_id), , drop = FALSE]
    candidate$source_sha256 <- source_row$source_sha256
    candidate
  })
}

.ggchord_common_dna_cache <- new.env(parent = emptyenv())

ggchord_common_dna_index <- function(feature_table, split_segments,
                                     source_sequences = character(),
                                     use_cache = FALSE,
                                     full_feature_table = NULL) {
  n <- nrow(feature_table)
  fids <- as.character(feature_table$common_feature_id)
  if (use_cache && is.null(.ggchord_common_dna_cache$index) && !is.null(full_feature_table)) {
    # Always populate the shared built-in cache from the UNFILTERED table so a
    # filtered first call never poisons the cache.
    full_idx <- ggchord_common_dna_index(full_feature_table, split_segments,
      source_sequences = source_sequences, use_cache = FALSE)
    .ggchord_common_dna_cache$index <- full_idx
  }
  if (use_cache && !is.null(.ggchord_common_dna_cache$index)) {
    cached <- .ggchord_common_dna_cache$index
    if (identical(cached$fids, fids)) return(cached)
    at <- match(fids, cached$fids)
    if (!anyNA(at)) {
      pq_sub <- cached$plus_q[at]
      mq_sub <- cached$minus_q[at]
      used_q <- sort(unique(c(pq_sub, mq_sub)))
      used_q <- used_q[used_q > 0L]
      pq_new <- ifelse(pq_sub > 0L, match(pq_sub, used_q), 0L)
      mq_new <- ifelse(mq_sub > 0L, match(mq_sub, used_q), 0L)
      return(list(
        fids = fids,
        parts = cached$parts[at],
        spans = cached$spans[at],
        queries = cached$queries[used_q],
        q_lens = cached$q_lens[used_q],
        plus_q = as.integer(pq_new),
        minus_q = as.integer(mq_new)
      ))
    }
  }
  parts_list <- vector("list", n)
  spans <- integer(n)
  plus_s <- character(n)
  minus_s <- character(n)
  for (i in seq_len(n)) {
    seg <- split_segments[[fids[i]]]
    if (is.null(seg)) next
    parts <- ggchord_common_pattern_parts(seg, source_sequences)
    if (!nrow(parts) || any(parts$length_bp < 0L) ||
        any(parts$segment_type != "gap" & !nzchar(parts$dna))) next
    span <- as.integer(sum(parts$length_bp))
    if (!span) next
    parts_list[[i]] <- parts
    spans[i] <- span
    seg_is_gap <- (parts$segment_type == "gap")
    fwd_pieces <- ifelse(seg_is_gap, strrep("N", parts$length_bp), toupper(parts$dna))
    plus_s[i] <- paste0(fwd_pieces, collapse = "")
    rev_idx <- seq.int(nrow(parts), 1L)
    rev_pieces <- character(nrow(parts))
    for (k in seq_along(rev_idx)) {
      r <- rev_idx[k]
      rev_pieces[k] <- if (seg_is_gap[r]) strrep("N", parts$length_bp[r]) else ggchord_reverse_complement(parts$dna[r])
    }
    minus_s[i] <- paste0(rev_pieces, collapse = "")
  }
  valid <- which(spans > 0L)
  queries <- unique(c(plus_s[valid], minus_s[valid]))
  q_lens <- nchar(queries)
  plus_q <- integer(n); minus_q <- integer(n)
  if (length(valid)) {
    plus_q[valid] <- match(plus_s[valid], queries)
    minus_q[valid] <- match(minus_s[valid], queries)
  }
  idx <- list(
    fids = fids, parts = parts_list, spans = spans,
    queries = queries, q_lens = q_lens,
    plus_q = plus_q, minus_q = minus_q
  )
  if (use_cache && is.null(.ggchord_common_dna_cache$index)) {
    .ggchord_common_dna_cache$index <- idx
  }
  idx
}

ggchord_match_common_dna <- function(target, seq_id, feature, segments,
                                     circular, metadata,
                                     source_sequences = character()) {
  parts <- ggchord_common_pattern_parts(segments, source_sequences)
  if (!nrow(parts) || any(parts$length_bp < 0L) ||
      any(parts$segment_type != "gap" & !nzchar(parts$dna))) return(list())
  span <- sum(parts$length_bp)
  target_length <- nchar(target)
  if (!span || span > target_length) return(list())
  search <- if (circular && span > 1L) {
    paste0(target, substr(target, 1L, span - 1L))
  } else target
  plus_pattern <- ggchord_common_regex(parts, FALSE)
  minus_pattern <- ggchord_common_regex(parts, TRUE)
  patterns <- list("+" = plus_pattern)
  if (!identical(plus_pattern, minus_pattern)) patterns[["-"]] <- minus_pattern
  out <- list()
  for (observed in names(patterns)) {
    hits <- ggchord_overlapping_regex_starts(
      patterns[[observed]], search, target_length
    )
    for (hit in hits) {
      target_segments <- ggchord_common_target_segments(
        parts, hit, target_length, observed == "-", circular
      )
      finish <- hit + span - 1L
      out[[length(out) + 1L]] <- ggchord_common_candidate(
        seq_id, feature, "dna_exact", hit,
        ggchord_wrap_position(finish, target_length, circular),
        ggchord_common_strand(feature$directionality_label, observed),
        finish > target_length, target_segments, metadata = metadata
      )
    }
  }
  out
}

ggchord_genetic_code <- local({
  bases <- strsplit(c(
    "TTT F TTC F TTA L TTG L TCT S TCC S TCA S TCG S TAT Y TAC Y TAA * TAG *",
    "TGT C TGC C TGA * TGG W CTT L CTC L CTA L CTG L CCT P CCC P CCA P CCG P",
    "CAT H CAC H CAA Q CAG Q CGT R CGC R CGA R CGG R ATT I ATC I ATA I ATG M",
    "ACT T ACC T ACA T ACG T AAT N AAC N AAA K AAG K AGT S AGC S AGA R AGG R",
    "GTT V GTC V GTA V GTG V GCT A GCC A GCA A GCG A GAT D GAC D GAA E GAG E",
    "GGT G GGC G GGA G GGG G"
  ), "[[:space:]]+")
  tokens <- unlist(bases)
  setNames(tokens[seq(2L, length(tokens), 2L)],
                  tokens[seq(1L, length(tokens), 2L)])
})

ggchord_translate_frame <- function(sequence, frame, code = ggchord_genetic_code) {
  last <- nchar(sequence) - ((nchar(sequence) - frame + 1L) %% 3L)
  if (last < frame + 2L) return("")
  starts <- seq.int(frame, last - 2L, by = 3L)
  codons <- substring(sequence, starts, starts + 2L)
  aa <- unname(code[codons])
  aa[is.na(aa)] <- "X"
  paste0(aa, collapse = "")
}

ggchord_normalize_protein <- function(x) {
  if (length(x) == 0L || is.na(x) || !nzchar(x)) return("")
  gsub("[^A-Z*]", "", toupper(x))
}

ggchord_common_protein_frames <- function(target, code = ggchord_genetic_code) {
  rc <- ggchord_reverse_complement(target)
  out <- list()
  for (strand in c("+", "-")) for (frame in 1:3) {
    dna <- if (strand == "+") target else rc
    out[[paste0(strand, frame)]] <- list(
      strand = strand, frame = frame,
      protein = ggchord_translate_frame(dna, frame, code)
    )
  }
  out
}

ggchord_common_protein_coordinates <- function(frame, aa_start, aa_length,
                                                seq_length) {
  rc_start <- frame$frame + (aa_start - 1L) * 3L
  rc_end <- rc_start + aa_length * 3L - 1L
  if (frame$strand == "+") c(start = rc_start, end = rc_end) else
    c(start = seq_length - rc_end + 1L, end = seq_length - rc_start + 1L)
}

# Maximize the number of independent qualified intervals. Resolve ties
# with the existing priorities of span, coverage, and identity.
ggchord_common_independent_hits <- function(hits, end = hits$start + hits$aa_length - 1) {
  if (nrow(hits) < 2L) return(hits)
  at <- order(end, hits$start, -hits$coverage, -hits$identity)
  hits <- hits[at, , drop = FALSE]
  end <- end[at]
  span <- end - hits$start + 1
  previous <- findInterval(hits$start - 1, end)
  n <- nrow(hits)
  scores <- matrix(0, nrow = n + 1L, ncol = 4L)
  take <- logical(n)
  for (i in seq_len(n)) {
    offered <- scores[previous[i] + 1L, ] +
      c(1, span[i], hits$coverage[i], hits$identity[i])
    skipped <- scores[i, ]
    differing <- which(offered != skipped)[1L]
    take[i] <- !is.na(differing) && offered[differing] > skipped[differing]
    scores[i + 1L, ] <- if (take[i]) offered else skipped
  }
  selected <- integer(n)
  k <- 0L
  i <- n
  while (i > 0L) {
    if (take[i]) {
      k <- k + 1L
      selected[k] <- i
      i <- previous[i]
    } else i <- i - 1L
  }
  hits[rev(selected[seq_len(k)]), , drop = FALSE]
}

ggchord_common_gapped_extension <- function(reference, target, min_identity,
    min_coverage, existing = data.frame()) {
  nr <- nchar(reference)
  # Extend the existing heuristic conservatively. Bound total substitutions,
  # insertions and deletions as well as applying the existing separate
  # identity and coverage thresholds to the selected minimum-edit path.
  edits <- max(1L, floor(nr * (1 - min_identity * min_coverage) + 1e-8))
  # Identity includes inserted columns in its denominator. A fully matched
  # reference can therefore still meet the threshold with more insertions
  # than the mismatch-only bound permits. A minimum-edit path costs at most
  # nr deletions, so the extension does not need a larger budget.
  insertion_budget <- if (min_identity > 0)
    min(nr, floor(nr * (1 - min_identity) / min_identity + 1e-8)) else nr
  edits <- max(edits, insertion_budget)
  windows <- .Call(c_protein_gapped_windows, reference, target, as.integer(edits))
  if (!nrow(windows)) return(data.frame())
  span <- nr + edits
  width <- max(2 * span, min(4096, floor(2e6 / nr)))
  minimum_target <- max(1, ceiling(nr * min_coverage - 1e-8))
  output <- lapply(seq_len(nrow(windows)), function(i) {
    lo <- windows[i, 1L]
    hi <- windows[i, 2L]
    # Adjacent windows overlap by at least the maximum target span minus
    # one, so an eligible alignment is never split across window edges.
    starts <- seq(lo, max(lo, hi - span + 1), by = width - span + 1)
    lapply(starts, function(start) {
      pending <- list(c(start, min(hi, start + width - 1)))
      retained <- list()
      alternatives <- list()
      while (length(pending)) {
        bounds <- pending[[length(pending)]]
        pending[[length(pending)]] <- NULL
        if (diff(bounds) + 1 < minimum_target) next
        fragment <- substr(target, bounds[1L], bounds[2L])
        multiple <- diff(bounds) + 1L >= 2 * minimum_target
        if (multiple) {
          scans <- .Call(c_semi_global_adist_ends, reference, fragment)
          ad <- scans[[1L]]
        } else ad <- .Call(c_semi_global_adist, reference, fragment)
        if (ad[1L] > edits) next
        if (multiple) {
          ends <- scans[[2L]]
          aligned <- nr - ends[, 3L]
          identity <- (aligned - ends[, 4L]) / (nr + ends[, 2L])
          coverage <- aligned / nr
          aa_length <- ends[, 6L] - ends[, 5L] + 1L
          keep <- ends[, 1L] <= edits & identity >= min_identity &
            coverage >= min_coverage & aa_length > 0L
          if (sum(keep) > 1L) {
            independent <- ggchord_common_independent_hits(data.frame(
              start = bounds[1L] + ends[keep, 5L] - 1L,
              identity = identity[keep], coverage = coverage[keep],
              aa_length = aa_length[keep], ref_lo = 1L))
            if (nrow(independent) > 1L)
              alternatives[[length(alternatives) + 1L]] <- independent
          }
        }
        aligned <- nr - ad[3L]
        aln_cols <- nr + ad[2L]
        identity <- if (aln_cols > 0L) (aligned - ad[4L]) / aln_cols else 0
        coverage <- aligned / nr
        aa_length <- ad[6L] - ad[5L] + 1L
        at <- bounds[1L] + ad[5L] - 1L
        if (aa_length > 0L) {
          # A stronger or rejected minimum-edit hit must not conceal a disjoint
          # repeat within the same tiled window.
          if (at - bounds[1L] >= minimum_target)
            pending[[length(pending) + 1L]] <- c(bounds[1L], at - 1L)
          if (bounds[2L] - at - aa_length + 1L >= minimum_target)
            pending[[length(pending) + 1L]] <- c(at + aa_length, bounds[2L])
        }
        if (identity < min_identity || coverage < min_coverage || aa_length <= 0L) next
        retained[[length(retained) + 1L]] <- data.frame(start = at,
          identity = identity, coverage = coverage, aa_length = aa_length, ref_lo = 1L)
      }
      list(matches = do.call(rbind, retained), alternatives = do.call(rbind, alternatives))
    })
  })
  parts <- unlist(output, recursive = FALSE)
  matches <- unique(do.call(rbind, lapply(parts, `[[`, "matches"))) %||% data.frame()
  alternatives <- unique(do.call(rbind, lapply(parts, `[[`, "alternatives"))) %||% data.frame()
  if (nrow(alternatives)) {
    baseline <- unique(rbind(existing, matches))
    before <- ggchord_common_independent_hits(baseline)
    after <- ggchord_common_independent_hits(unique(rbind(baseline, alternatives)))
    # Add endpoint evidence only when the global minimum-edit hits would
    # conceal at least one additional independent qualifying copy.
    if (nrow(after) > nrow(before)) matches <- unique(rbind(matches, after))
  }
  matches
}

# The exact intervals are genomic, regardless of which reading frame or
# strand reported the hit. A codon is eligible only if all three of its
# nucleotides lie in the same unoccupied interval.
ggchord_common_protein_windows <- function(frame, gaps, target_length) {
  if (frame$strand == "-") {
    start <- target_length - gaps$end + 1
    end <- target_length - gaps$start + 1
  } else {
    start <- gaps$start
    end <- gaps$end
  }
  first <- pmax(1, ceiling((start - frame$frame) / 3) + 1)
  last <- pmin(nchar(frame$protein), floor((end - frame$frame - 2) / 3) + 1)
  keep <- first <= last
  windows <- data.frame(start = first[keep], end = last[keep])
  windows[order(windows$start), , drop = FALSE]
}

ggchord_common_approx_hits <- function(reference, target,
                                       min_identity, min_coverage, windows = NULL) {
  nr <- nchar(reference); nt <- nchar(target)
  if (nr < 40L || nt < 12L) return(data.frame())
  search <- function(lo, hi) {
    fragment <- if (lo == 1L && hi == nt) target else substr(target, lo, hi)
    ug <- .Call(c_protein_ungapped_hits, reference, fragment,
      as.double(min_identity), as.double(min_coverage))
    out <- if (length(ug[[1L]])) {
      data.frame(start = ug[[1L]], identity = ug[[2L]],
        coverage = ug[[3L]], aa_length = ug[[4L]], ref_lo = ug[[5L]])
    } else data.frame()
    if (nrow(out) && (lo != 1L || hi != nt)) {
      # An internal exclusion boundary is not a sequence end.
      keep <- (lo == 1L | out$ref_lo == 1L) &
        (hi == nt | out$ref_lo + out$aa_length - 1 == nr)
      out <- out[keep, , drop = FALSE]
    }
    gapped <- ggchord_common_gapped_extension(reference, fragment,
      min_identity, min_coverage, existing = out)
    # Retain distinct qualifying gapped/ungapped evidence for the resolver.
    if (nrow(gapped)) out <- unique(rbind(out, gapped))
    if (nrow(out) && lo != 1L) out$start <- out$start + lo - 1
    out
  }
  if (is.null(windows)) {
    out <- search(1L, nt)
  } else {
    minimum_target <- max(1, ceiling(nr * min_coverage - 1e-8))
    windows <- windows[windows$end - windows$start + 1 >= minimum_target, , drop = FALSE]
    if (!nrow(windows)) return(data.frame())
    parts <- lapply(seq_len(nrow(windows)), function(i)
      search(windows$start[i], windows$end[i]))
    out <- do.call(rbind, parts)
  }
  if (!nrow(out)) return(data.frame())
  out[order(-out$coverage, -out$identity, out$start), , drop = FALSE]
}

ggchord_match_common_protein <- function(target, seq_id, feature, frames,
                                         approximate, min_identity,
                                         min_coverage, metadata, gaps = NULL) {
  reference_with_stop <- ggchord_normalize_protein(feature$reference_protein)
  if (!nzchar(reference_with_stop)) return(list())
  reference <- reference_with_stop
  reference <- sub("\\*$", "", reference)
  if (!nzchar(reference)) return(list())
  out <- list(); target_length <- nchar(target)
  for (frame in frames) {
    if (!approximate) {
      hit <- ggchord_protein_match_starts(reference, frame$protein)
      if (!length(hit)) next
      matches <- data.frame(
        start = hit, identity = 1, coverage = 1,
        aa_length = nchar(reference), ref_lo = 1L
      )
      method <- "protein_exact"
    } else {
      windows <- if (!is.null(gaps))
        ggchord_common_protein_windows(frame, gaps, target_length)
      matches <- ggchord_common_approx_hits(
        reference, frame$protein, min_identity, min_coverage, windows
      )
      method <- "protein_approx"
    }
    if (!nrow(matches)) next
    for (i in seq_len(nrow(matches))) {
      include_stop <- !approximate && endsWith(reference_with_stop, "*") &&
        isTRUE(as.logical(feature$hitsStopCodon %||% FALSE)) &&
        substr(frame$protein,
          matches$start[i] + matches$aa_length[i],
          matches$start[i] + matches$aa_length[i]) == "*"
      matched_aa_length <- matches$aa_length[i] + as.integer(include_stop)
      coords <- ggchord_common_protein_coordinates(
        frame, matches$start[i], matched_aa_length, target_length
      )
      seg <- data.frame(
        segment_index = 1L, segment_type = "standard",
        start = as.integer(coords["start"]), end = as.integer(coords["end"]),
        length_bp = as.integer(matched_aa_length * 3L), translated = TRUE,
        segment_name = NA_character_,
        color = if ("segment_colors" %in% names(feature)) {
          strsplit(as.character(feature$segment_colors)[1L], ",", fixed = TRUE)[[1L]][1L]
        } else NA_character_,
        stringsAsFactors = FALSE
      )
      out[[length(out) + 1L]] <- ggchord_common_candidate(
        seq_id, feature, method, coords["start"], coords["end"],
        ggchord_common_strand(feature$directionality_label, frame$strand),
        FALSE, seg, matches$identity[i], matches$coverage[i], metadata
      )
    }
  }
  out
}

ggchord_resolve_common_candidates <- function(candidates, lengths) {
  if (!nrow(candidates)) return(candidates)
  method_rank <- match(candidates$match_method,
    c("reference_exact", "dna_exact", "protein_exact", "dna_near_exact",
      "protein_approx"))
  start <- as.double(candidates$start)
  end <- as.double(candidates$end)
  size <- unname(lengths[candidates$seq_id])
  wrap <- start > end
  span <- ifelse(wrap, size - start + end + 1, end - start + 1)
  ord <- order(candidates$seq_id, candidates$type, -span,
    -candidates$coverage, -candidates$identity, method_rank,
    candidates$common_feature_id, candidates$start)
  keep <- logical(nrow(candidates))
  keep[is.na(candidates$type)] <- TRUE
  hi <- ifelse(wrap, size, end)
  second_hi <- ifelse(wrap, end, 0)
  overlap <- function(lo1, hi1, lo2, hi2) pmax(0, pmin(hi1, hi2) - pmax(lo1, lo2) + 1)
  reciprocal_overlap <- function(i, rivals) {
    shared <- overlap(start[i], hi[i], start[rivals], hi[rivals]) +
      overlap(start[i], hi[i], 1, second_hi[rivals]) +
      overlap(1, second_hi[i], start[rivals], hi[rivals]) +
      overlap(1, second_hi[i], 1, second_hi[rivals])
    pmin(shared / span[i], shared / span[rivals])
  }
  by_reference <- split(ord, candidates$seq_id[ord], drop = TRUE)
  for (reference in by_reference) for (group in split(reference, candidates$type[reference], drop = TRUE)) {
    if (length(group) == 1L) {
      keep[group] <- TRUE
      next
    }
    reference_length <- size[group[1L]]
    sorted <- group[order(start[group])]
    # A retained rival needs at least 40% reciprocal overlap, so its
    # length cannot exceed the current span / .40. Index possible starts
    # in a conservative circular neighbourhood; extra seam candidates
    # are harmless because the split-interval overlap remains exact.
    starts <- c(start[sorted] - reference_length, start[sorted], start[sorted] + reference_length)
    indexed <- rep(sorted, 3L)
    reach <- pmin(reference_length, ceiling(span[group] / .40) + 1)
    first <- findInterval(start[group] - reach, starts, left.open = TRUE) + 1L
    last <- findInterval(start[group] + span[group], starts)
    for (j in seq_along(group)) {
      i <- group[j]
      rivals <- indexed[seq.int(first[j], last[j])]
      rivals <- unique(rivals[keep[rivals]])
      duplicate <- any(reciprocal_overlap(i, rivals) >= .40)
      if (!duplicate) keep[i] <- TRUE
    }
  }
  # A shifted match in a repetitive protein can suppress an independent
  # copy under reciprocal-overlap ranking. Recover the larger independent
  # set within the same feature when it remains compatible with every
  # settled rival belonging to other annotations.
  approx <- which(candidates$match_method == "protein_approx" & !wrap &
    !is.na(candidates$type) & !is.na(candidates$common_feature_id))
  groups <- split(approx, ggchord_annotation_key(candidates$seq_id[approx],
    candidates$common_feature_id[approx], candidates$type[approx]))
  for (group in groups) {
    if (length(group) < 3L) next
    sorted <- group[order(start[group], end[group])]
    clusters <- split(sorted, cumsum(c(TRUE, start[sorted][-1L] >
      head(cummax(end[sorted]), -1L))))
    for (cluster in clusters) {
      if (length(cluster) < 3L) next
      intervals <- data.frame(index = cluster, start = start[cluster],
        end = end[cluster], identity = candidates$identity[cluster],
        coverage = candidates$coverage[cluster])
      preferred <- ggchord_common_independent_hits(intervals, intervals$end)
      if (nrow(preferred) < 2L) next
      retained <- intervals[keep[cluster], , drop = FALSE]
      retained <- ggchord_common_independent_hits(retained, retained$end)
      if (nrow(preferred) <= nrow(retained)) next
      rivals <- setdiff(which(keep & candidates$seq_id == candidates$seq_id[cluster[1L]] &
        candidates$type == candidates$type[cluster[1L]]), cluster)
      conflicts <- function(i) any(reciprocal_overlap(i, rivals) >= .40)
      if (any(vapply(preferred$index, conflicts, logical(1)))) {
        # Competing annotations are fixed. Find the best independent set
        # among all candidates compatible with those annotations.
        eligible <- intervals[!vapply(intervals$index, conflicts, logical(1)), , drop = FALSE]
        preferred <- ggchord_common_independent_hits(eligible, eligible$end)
        if (nrow(preferred) <= nrow(retained)) next
      }
      keep[cluster] <- FALSE
      keep[preferred$index] <- TRUE
    }
  }
  candidates[keep, , drop = FALSE]
}

ggchord_empty_common_features <- function() {
  data.frame(
    seq_id = character(), start = integer(), end = integer(),
    strand = character(), cross_origin = logical(), type = character(),
    anno = character(), feature_color = character(),
    feature_label_colour = character(), feature_class = character(),
    feature_shape = character(),
    common_feature_id = character(),
    match_id = character(), match_method = character(), identity = numeric(),
    coverage = numeric(), confidence = character(), segment_count = integer(),
    segments = I(list()), database_id = character(),
    database_version = character(), source_sha256 = character(),
    stringsAsFactors = FALSE
  )
}

#' Find common biological features in DNA sequences
#'
#' Searches the built-in common-feature database (or a compatible custom
#' database). For restriction-site records use [find_restriction_sites()].
#' `confidence`, `identity` and `coverage` describe the reported match. The
#' confidence label is a deterministic heuristic. Protein matches are
#' reported within an individual reading frame. Exact protein hits and
#' qualifying approximate copies in disjoint genomic intervals can be
#' reported together. When repetitive sequences produce shifted overlapping
#' matches of the same feature, `resolve = "best"` retains a larger set of
#' independent qualifying intervals when compatible with other retained
#' annotations. `resolve = "all"` includes the overlapping candidate evidence.
#' Spliced, alternative-start and origin-crossing protein matches are
#' outside this search.
#'
#' @param sequence DNA text, a named character vector, or a data frame with
#'   `seq_id` and `sequence`.
#' @param database Optional normalized database list or custom data frame.
#' @param types,features Optional feature-type and feature-name/ID filters.
#' @param circular Search across the sequence origin.
#' @param mode One of `"dna"` (default), `"protein"` or `"reference"`. The
#'   reference option reads annotations of an exactly matched reference.
#' @param min_protein_identity,min_protein_coverage Approximate protein
#'   thresholds, each one finite number in `[0, 1]`.
#' @param resolve Return deterministic best annotations or every candidate.
#' @return One row per interval, ready for [geom_feature()] and
#'   [geom_feature_label()]. The leading columns are `seq_id`, `start`, `end`,
#'   `strand`, `label`, `type` and `feature_id`. Coordinates are one-based and
#'   inclusive. The `segments` list-column preserves individual spans of a
#'   joined or origin-crossing interval. Pass `type` directly to
#'   [pal_feature_type()] for the type colour. `feature_color` holds the
#'   record colour when available. Shape hints and match evidence follow.
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @param genetic_code Code identifier for protein matching. Protein mode
#'   requires a code in the input table or this argument.
#' @examples
#' database <- data.frame(feature_id = "marker", name = "Marker",
#'   sequence = "AACCGG", type = "misc_feature")
#' find_common_features(c(A = "TTAACCGGTT"), database = database)
find_common_features <- function(sequence, database = NULL, types = NULL, features = NULL,
    circular = NULL, mode = "dna", genetic_code = NULL, min_protein_identity = 0.9,
    min_protein_coverage = 0.8, resolve = "best") {

  caller <- "find_common_features()"
  mode <- ggchord_match_arg(mode, c("dna", "protein", "reference"))
  resolve <- ggchord_match_arg(resolve, c("best", "all"))
  thresholds <- c(min_protein_identity, min_protein_coverage)
  if (length(min_protein_identity) != 1L || length(min_protein_coverage) != 1L ||
      !is.numeric(min_protein_identity) || !is.numeric(min_protein_coverage) ||
      any(!is.finite(thresholds)) ||
      any(thresholds < 0 | thresholds > 1)) {
    ggchord_stop("find_common_features(): protein thresholds must each be one finite number in [0, 1]")
  }
  input <- ggchord_normalize_sequence_input(sequence, caller)
  topology <- ggchord_search_topology(sequence, circular, input$ids, caller)
  codes <- if (mode == "protein") ggchord_feature_search_codes(sequence, genetic_code, input$ids, caller)
  db <- ggchord_common_database(database)
  finish <- function(out, candidates = out) {
    out$feature_id <- make.unique(out$match_id)
    out$label <- out$anno
    out$method <- out$match_method
    cross <- which(out$cross_origin)
    source_length <- nchar(input$sequences[match(out$seq_id, input$ids)])
    for (j in cross) {
      parts <- out$segments[[j]]
      if (is.null(parts)) parts <- ggchord_segment_search_matches(out$start[j], out$end[j], source_length[j])[[1L]]
      if (is.data.frame(parts)) {
        parts <- ggchord_rbind_fill(lapply(seq_len(nrow(parts)), function(k) {
          part <- parts[k, , drop = FALSE]
          if (part$start <= part$end) return(part)
          wrapped <- part[rep(1L, 2), , drop = FALSE]
          wrapped$start <- c(part$start, 1)
          wrapped$end <- c(source_length[j], part$end)
          if ("length_bp" %in% names(wrapped)) wrapped$length_bp <- wrapped$end - wrapped$start + 1L
          wrapped
        }))
        parts$segment_index <- seq_len(nrow(parts))
      }
      out$segments[[j]] <- parts
    }
    out$start[cross] <- 1
    out$end[cross] <- source_length[cross]
    out <- ggchord_search_annotation_table(out, "interval")
    ggchord_attach_data_report(out, "find_common_features", inputs = input$ids,
      metadata = list(mode = mode, resolve = resolve, database = db$metadata, topology = topology,
        genetic_code = codes, thresholds = thresholds, candidates = candidates))
  }
  if (mode == "reference" && any(!input$sequences %in% db$reference_sequences$sequence))
    ggchord_stop(caller, ": reference mode requires matching complete source characters")
  if (is.null(database) && !is.null(.ggchord_common_dna_cache$runtime_db)) {
    cached_db <- .ggchord_common_dna_cache$runtime_db
    feature_table <- cached_db$feature_table
    split_segments <- cached_db$split_segments
    source_sequences <- cached_db$source_sequences
  } else {
    feature_table <- ggchord_common_feature_columns(
      as.data.frame(db$features, stringsAsFactors = FALSE)
    )
    segment_table <- as.data.frame(db$segments, stringsAsFactors = FALSE)
    segment_id_column <- intersect(c("common_feature_id", "feature_id"),
      names(segment_table))[1L]
    coordinate_backed <- all(c("source_sequence_id",
      "start_1based_inclusive", "end_1based_inclusive") %in%
      names(segment_table))
    embedded_dna <- "dna_sequence_top_strand" %in% names(segment_table)
    if (!all(c("common_feature_id", "name", "type") %in% names(feature_table)) ||
        is.na(segment_id_column) ||
        !all(c("segment_index", "segment_type", "length_bp") %in%
          names(segment_table)) || (!coordinate_backed && !embedded_dna)) {
      ggchord_stop("find_common_features(): malformed feature database")
    }
    source_sequences <- ggchord_common_source_sequence_map(db)
    if (coordinate_backed && !length(source_sequences)) {
      ggchord_stop("find_common_features(): source sequence is missing")
    }
    split_segments <- split(segment_table,
      factor(segment_table[[segment_id_column]],
        levels = unique(segment_table[[segment_id_column]])))
    feature_table <- ggchord_common_runtime_features(feature_table,
      split_segments, db$qualifiers %||% data.frame(), source_sequences)
    if (is.null(database)) {
      .ggchord_common_dna_cache$runtime_db <- list(
        feature_table = feature_table,
        split_segments = split_segments,
        source_sequences = source_sequences
      )
    }
  }
  if (!is.null(types)) {
    if (!is.character(types) || anyNA(types))
      ggchord_stop("find_common_features(): types must be character")
    feature_table <- feature_table[tolower(feature_table$type) %in%
      tolower(types), , drop = FALSE]
  }
  if (!is.null(features)) {
    if (!is.character(features) || anyNA(features))
      ggchord_stop("find_common_features(): features must be character")
    feature_table <- feature_table[
      tolower(feature_table$name) %in% tolower(features) |
        feature_table$common_feature_id %in% features, , drop = FALSE]
  }
  if (!nrow(feature_table)) return(finish(ggchord_empty_common_features()))
  candidates <- list()
  for (s in seq_along(input$sequences)) {
    target <- input$sequences[s]; seq_id <- input$ids[s]
    circular <- topology[s]
    if (mode == "reference") {
      reference_hits <- ggchord_common_reference_candidates(
        target, seq_id, db, types = types, features = features
      )
      reference_hits <- Filter(function(hit) circular || !isTRUE(hit$cross_origin), reference_hits)
      candidates <- c(candidates, reference_hits)
      next
    }
    if (mode == "dna") {
      dna_index <- ggchord_common_dna_index(feature_table, split_segments, source_sequences,
                                            use_cache = is.null(database),
                                            full_feature_table = if (is.null(database)) .ggchord_common_dna_cache$runtime_db$feature_table else NULL)
      target_len <- nchar(target)
      valid_q <- which(dna_index$q_lens > 0L & dna_index$q_lens <= target_len)
      if (length(valid_q)) {
        max_span <- max(dna_index$q_lens[valid_q])
        search_seq <- if (circular && max_span > 1L) {
          paste0(target, substr(target, 1L, min(target_len, max_span - 1L)))
        } else target
        scan_res <- .Call(c_iupac_scan_all, search_seq, dna_index$queries[valid_q], as.integer(target_len))
        hit_q <- valid_q[scan_res[[1L]]]
        hit_pos <- scan_res[[2L]]
        if (length(hit_q)) {
          hits_by_q <- split(hit_pos, hit_q)
          q_hit_ids <- as.integer(names(hits_by_q))
          hits_lookup <- vector("list", length(dna_index$queries))
          hits_lookup[q_hit_ids] <- hits_by_q
          # Iterate matched features in original feature_table order
          matched_feats <- sort(unique(c(
            which(dna_index$plus_q %in% q_hit_ids),
            which(dna_index$minus_q %in% q_hit_ids)
          )))
          for (i in matched_feats) {
            feature <- feature_table[i, , drop = FALSE]
            parts <- dna_index$parts[[i]]
            span <- dna_index$spans[i]
            pq <- dna_index$plus_q[i]; mq <- dna_index$minus_q[i]
            strands_to_check <- if (pq == mq) "+" else c("+", "-")
            for (observed in strands_to_check) {
              qi <- if (observed == "+") pq else mq
              hits <- hits_lookup[[qi]]
              if (!length(hits)) next
              for (hit in hits) {
                target_segments <- ggchord_common_target_segments(
                  parts, hit, target_len, observed == "-", circular
                )
                hit_end <- hit + span - 1L
                candidates[[length(candidates) + 1L]] <- ggchord_common_candidate(
                  seq_id, feature, "dna_exact", hit,
                  ggchord_wrap_position(hit_end, target_len, circular),
                  ggchord_common_strand(feature$directionality_label, observed),
                  hit_end > target_len, target_segments, metadata = db$metadata
                )
              }
            }
          }
        }
      }
    }
    if (mode == "protein") {
      genetic_table <- if (codes[s] == 1) ggchord_genetic_code else {
        ggchord_conversion_require("Biostrings", caller)
        tryCatch(Biostrings::getGeneticCode(as.character(codes[s])),
          error = function(e) ggchord_stop(caller, ": unsupported genetic_code ", codes[s]))
      }
      frames <- ggchord_common_protein_frames(target, genetic_table)
      exact <- vector("list", nrow(feature_table))
      for (i in seq_len(nrow(feature_table))) {
        feature <- feature_table[i, , drop = FALSE]
        hit <- ggchord_match_common_protein(
          target, seq_id, feature, frames, FALSE,
          min_protein_identity, min_protein_coverage, db$metadata
        )
        if (length(hit)) {
          candidates <- c(candidates, hit)
          exact[[i]] <- hit
        }
      }
      translated <- !is.na(feature_table$translated_any) & feature_table$translated_any
      approximate_rows <- which(translated)
      for (i in approximate_rows) {
        feature <- feature_table[i, , drop = FALSE]
        gaps <- NULL
        if (length(exact[[i]])) {
          starts <- vapply(exact[[i]], function(hit) as.double(hit$start), numeric(1))
          ends <- vapply(exact[[i]], function(hit) as.double(hit$end), numeric(1))
          at <- order(starts)
          gaps <- data.frame(start = c(1, cummax(ends[at]) + 1),
            end = c(starts[at] - 1, nchar(target)))
          gaps <- gaps[gaps$start <= gaps$end, , drop = FALSE]
        }
        hit <- ggchord_match_common_protein(target, seq_id, feature, frames, TRUE,
          min_protein_identity, min_protein_coverage, db$metadata, gaps)
        if (length(hit)) candidates <- c(candidates, hit)
      }
    }
  }
  if (!length(candidates)) return(ggchord_mark_table(finish(ggchord_empty_common_features()), "feature"))
  observed <- out <- ggchord_rbind_fill(candidates)
  if (resolve == "best") {
    lengths <- setNames(nchar(input$sequences), input$ids)
    out <- ggchord_resolve_common_candidates(out, lengths)
  }
  out <- out[order(out$seq_id, out$start, out$end, out$type,
    out$common_feature_id, out$match_method), , drop = FALSE]
  rownames(out) <- NULL
  ggchord_mark_table(finish(out, observed), "feature")
}

ggchord_expand_feature_segments <- function(data) {
  if (!"segments" %in% names(data) || !is.list(data$segments) || !nrow(data)) {
    return(data)
  }
  domain_map <- attr(data, "ggchord_domain_map", exact = TRUE)
  cell <- if (!is.null(domain_map)) {
    ggchord_cell_width(data$seq_id, domain_map)
  } else if ("domain_type" %in% names(data)) {
    as.integer(!ggchord_is_point_domain(data$domain_type))
  } else rep.int(as.integer(!isTRUE(attr(data, "ggchord_continuous_domain"))), nrow(data))
  rows <- list()
  for (i in seq_len(nrow(data))) {
    segments <- data$segments[[i]]
    if (!is.data.frame(segments) || !nrow(segments)) {
      row <- data[i, , drop = FALSE]
      row$.biological_source_row <- i
      rows[[length(rows) + 1L]] <- row
      next
    }
    ggchord_require_columns(segments, c("start", "end"), "Feature segments")
    if (is.null(segments$segment_index)) segments$segment_index <- seq_len(nrow(segments))
    if (is.null(segments$segment_type)) segments$segment_type <- rep("standard", nrow(segments))
    segments$color <- NULL
    cleavage_arrows <- numeric()
    # Keep circular segment endpoints as provided. Flattening start/end with
    # min/max would fill real gaps or turn the display seam into a false gap.
    # Contiguous same-colour runs are joined later, with the real source length.
    if (is.finite(data$start[i]) && is.finite(data$end[i]) &&
        data$start[i] > data$end[i]) {
      row <- data[i, , drop = FALSE]
      row$.biological_source_row <- i
      visible <- segments[!segments$segment_type %in% "gap", , drop = FALSE]
      if (!nrow(visible)) next
      runs <- lapply(seq_len(nrow(visible)), function(j) {
        segment <- visible[j, , drop = FALSE]
        direction <- as.character(data$strand[i])
        at_start <- segment$start == data$start[i]
        at_end <- segment$end == data$end[i]
        colour <- as.character(segment$color %||% NA_character_)
        if (!is.na(colour) && tolower(colour) == "nocolor") colour <- "#FFFFFF"
        run <- data.frame(start=segment$start,end=segment$end,
          segment_index=segment$segment_index,color=colour,
          draw_head=if (direction == "-") at_start else direction != "." && at_end,
          draw_start_head=direction == "+/-" && at_start,
          stringsAsFactors=FALSE)
        inside <- if (segment$start > segment$end) {
          cleavage_arrows > segment$start | cleavage_arrows < segment$end
        } else cleavage_arrows > segment$start & cleavage_arrows < segment$end
        run$boundaries <- I(list(cleavage_arrows[inside]))
        run$boundary_styles <- I(list(rep("dotted", sum(inside))))
        run
      })
      row$.feature_runs <- I(list(ggchord_rbind_fill(runs)))
      rows[[length(rows) + 1L]] <- row
      next
    }
    segments$.lo <- pmin(segments$start, segments$end)
    segments$.hi <- pmax(segments$start, segments$end)
    segments <- segments[order(segments$.lo, segments$.hi,
      segments$segment_index), , drop = FALSE]
    standard <- !segments$segment_type %in% "gap"
    if (!any(standard)) next

    # A segmented database record describes one biological feature. Adjacent
    # standard segments therefore share one outline and one arrowhead; their
    # joins are retained as internal boundaries. Explicit gaps, coordinate
    # gaps, and colour changes start a new visible feature run.
    runs <- list()
    current <- integer()
    previous_hi <- NA_real_
    previous_colour <- NA_character_
    for (j in seq_len(nrow(segments))) {
      if (!standard[j]) {
        if (length(current)) runs[[length(runs) + 1L]] <- current
        current <- integer()
        previous_hi <- NA_real_
        previous_colour <- NA_character_
        next
      }
      colour <- if ("color" %in% names(segments)) {
        as.character(segments$color[j])
      } else NA_character_
      colour_changed <- length(current) && !is.na(colour) &&
        !is.na(previous_colour) && !identical(colour, previous_colour)
      disconnected <- length(current) && segments$.lo[j] > previous_hi + cell[i]
      if (length(current) && (colour_changed || disconnected)) {
        runs[[length(runs) + 1L]] <- current
        current <- integer()
      }
      current <- c(current, j)
      previous_hi <- if (length(current) == 1L) segments$.hi[j] else
        max(previous_hi, segments$.hi[j])
      previous_colour <- colour
    }
    if (length(current)) runs[[length(runs) + 1L]] <- current

    biological_direction <- as.character(data$strand[i] %||% "+")
    visible_runs <- list()
    for (j in seq_along(runs)) {
      run <- segments[runs[[j]], , drop = FALSE]
      run_start <- min(run$.lo)
      run_end <- max(run$.hi)
      # Contiguous source segments remain one outline, but their joins are
      # visible dotted boundaries. A non-solid style on the following segment
      # overrides that default. Use the preceding segment end so a cleavage at
      # the same biological join de-duplicates cleanly.
      boundaries <- if (nrow(run) > 1L) {
        as.numeric(head(run$.hi, -1L))
      } else numeric()
      boundary_styles <- rep("dotted", length(boundaries))
      if (length(boundaries) && "line_style" %in% names(run)) {
        following_style <- as.character(run$line_style[-1L])
        explicit <- !is.na(following_style) & nzchar(following_style) &
          following_style != "solid"
        boundary_styles[explicit] <- following_style[explicit]
      }
      cleavage <- cleavage_arrows[
        cleavage_arrows > run_start & cleavage_arrows < run_end
      ]
      boundaries <- c(boundaries, cleavage)
      boundary_styles <- c(boundary_styles, rep("dotted", length(cleavage)))
      if (length(boundaries)) {
        order_boundary <- order(boundaries, boundary_styles == "dotted")
        boundaries <- boundaries[order_boundary]
        boundary_styles <- boundary_styles[order_boundary]
        keep <- !duplicated(boundaries)
        boundaries <- boundaries[keep]
        boundary_styles <- boundary_styles[keep]
      }
      run_colour <- NA_character_
      if ("color" %in% names(run)) {
        colour_values <- run$color[!is.na(run$color) & nzchar(run$color)]
        colour_values[tolower(colour_values) == "nocolor"] <- "#FFFFFF"
        if (length(colour_values)) run_colour <- as.character(colour_values[1L])
      }
      visible_runs[[j]] <- data.frame(
        start = run_start, end = run_end,
        segment_index = min(run$segment_index),
        color = run_colour,
        draw_head = if (biological_direction == "-") {
          j == 1L
        } else biological_direction != "." && j == length(runs),
        draw_start_head = biological_direction == "+/-" && j == 1L,
        stringsAsFactors = FALSE
      )
      visible_runs[[j]]$boundaries <- I(list(as.numeric(boundaries)))
      visible_runs[[j]]$boundary_styles <- I(list(boundary_styles))
    }
    row <- data[i, , drop = FALSE]
    row$.biological_source_row <- i
    row$.feature_runs <- I(list(ggchord_rbind_fill(visible_runs)))
    rows[[length(rows) + 1L]] <- row
  }
  out <- ggchord_rbind_fill(rows)
  rownames(out) <- NULL
  out
}

# Expand renderer runs only after track assignment. The layout and label
# stages continue to see one row per biological feature.
ggchord_expand_feature_render_runs <- function(data, lengths = NULL,
                                               circular = FALSE, continuous = FALSE,
                                               domain_type = NULL) {
  if (!".feature_runs" %in% names(data) || !is.list(data$.feature_runs) ||
      !nrow(data)) return(data)
  rows <- list()
  for (i in seq_len(nrow(data))) {
    runs <- data$.feature_runs[[i]]
    if (!is.data.frame(runs) || !nrow(runs)) {
      # Set the ordinary row's defaults before binding it with explicit runs.
      # Otherwise fill columns become NA, which isTRUE() treats as a veto.
      row <- data[i, , drop = FALSE]
      row$.feature_draw_head <- row$.feature_draw_head %||% TRUE
      row$.feature_draw_start_head <- row$.feature_draw_start_head %||%
        identical(as.character(row$.feature_biological_strand %||% row$strand), "+/-")
      rows[[length(rows) + 1L]] <- row
      next
    }
    if (isTRUE(circular) && nrow(runs) > 1L && !isFALSE(data$.window_complete_circle[i])) {
      id <- as.character(data$seq_id[i])
      is_pt <- if (!is.null(domain_type)) ggchord_cell_width(id, domain_type) == 0 else isTRUE(continuous)
      length <- unname(lengths[id])
      segments <- data$segments[[i]]
      wraps <- isTRUE(data$cross_origin[i]) || isTRUE(data$crosses_origin[i]) ||
        data$start[i] > data$end[i] ||
        ggchord_segments_cross_seam(segments, length, is_pt)
      if (wraps && length(length) == 1L && is.finite(length)) {
        strand <- (data$.feature_biological_strand %||% data$strand)[i]
        runs <- ggchord_join_circular_feature_runs(runs, length, strand, segments,
          continuous = is_pt)
      }
    }
    for (j in seq_len(nrow(runs))) {
      row <- data[i, , drop = FALSE]
      row$start <- runs$start[j]
      row$end <- runs$end[j]
      row$.segment_index <- runs$segment_index[j]
      # Only the clipped piece loses its terminal cap; a separate piece may
      # own the true head on the same side of a wrapped feature.
      if (!is.null(runs$.truncated_left)) row$.truncated_left <- runs$.truncated_left[j]
      if (!is.null(runs$.truncated_right)) row$.truncated_right <- runs$.truncated_right[j]
      row$.feature_draw_head <- runs$draw_head[j]
      row$.feature_draw_start_head <- runs$draw_start_head[j]
      row$.feature_boundaries <- I(list(runs$boundaries[[j]]))
      row$.feature_boundary_styles <- I(list(runs$boundary_styles[[j]]))
      if (!is.na(runs$color[j]) && nzchar(runs$color[j])) {
        row$feature_color <- if (tolower(runs$color[j]) == "nocolor") {
          "#FFFFFF"
        } else runs$color[j]
      }
      rows[[length(rows) + 1L]] <- row
    }
  }
  out <- ggchord_rbind_fill(rows)
  rownames(out) <- NULL
  out
}

ggchord_segments_cross_seam <- function(segments, length, continuous = FALSE) {
  if (!is.data.frame(segments) || is.null(segments$segment_index) ||
      length(length) != 1L || !is.finite(length)) return(FALSE)
  pieces <- segments[!(segments$segment_type %||% "standard") %in% "gap", , drop = FALSE]
  pieces <- pieces[order(pieces$segment_index), , drop = FALSE]
  origin <- if (continuous) 0 else 1
  any(head(pieces$end, -1L) == length & tail(pieces$start, -1L) == origin)
}

# The source table may store an ascending bounding interval for a wrapped
# entity. Use its segment order for the terminal heads, and merge the runs
# meeting at the display seam only if they truly continue across it.
ggchord_join_circular_feature_runs <- function(runs, sequence_length, strand, segments, join = TRUE,
                                              continuous = FALSE) {
  before <- which(runs$end == sequence_length)
  origin <- if (continuous) 0 else 1
  after <- which(runs$start == origin)
  if (length(before) != 1L || length(after) != 1L || before == after) return(runs)

  # Along a wrapped entity, source positions increase up to the seam, then
  # restart at the domain's origin. The segment order survives the coordinate sort used to
  # construct runs. A start/end exactly at the seam is a real biological
  # end only when its counterpart is absent.
  order <- order(runs$segment_index, seq_len(nrow(runs)))
  if (match(before, order) > match(after, order)) order <- rev(order)
  runs$draw_head[] <- FALSE
  runs$draw_start_head[] <- FALSE
  if (strand == "-") runs$draw_head[order[1L]] <- TRUE
  if (strand %in% c("+", "+/-")) runs$draw_head[tail(order, 1L)] <- TRUE
  if (strand == "+/-") runs$draw_start_head[order[1L]] <- TRUE
  if (!join) return(runs)

  gap <- if (is.data.frame(segments)) segments[segments$segment_type %in% "gap", , drop = FALSE]
  seam_gap <- NROW(gap) && any(gap$start > gap$end |
    gap$start <= origin | gap$end >= sequence_length)
  if (seam_gap || !identical(tolower(runs$color[before]), tolower(runs$color[after])))
    return(runs)
  runs$end[before] <- runs$end[after]
  runs$draw_head[before] <- runs$draw_head[before] || runs$draw_head[after]
  runs$draw_start_head[before] <- runs$draw_start_head[before] || runs$draw_start_head[after]
  runs$boundaries[[before]] <- c(runs$boundaries[[before]], runs$boundaries[[after]])
  runs$boundary_styles[[before]] <- c(runs$boundary_styles[[before]], runs$boundary_styles[[after]])
  runs[-after, , drop = FALSE]
}
