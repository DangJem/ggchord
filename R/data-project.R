# CDS coordinate maps use the GFF3 phase definition, not genomic frame.
# Specification: https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md

ggchord_project_integer <- function(x, name, caller, minimum = 1) {
  if (!is.numeric(x) || !is.null(dim(x)) ||
      any(!is.finite(x) | x < minimum | x > 2^53 - 1 | x != floor(x)))
    ggchord_stop(caller, ": ", name, " must contain finite integer values >= ", minimum)
  out <- as.numeric(x)
  names(out) <- names(x)
  out
}

ggchord_project_model <- function(cds, caller) {
  if (!inherits(cds, "ggchord_cds") || !is.data.frame(cds$models) || !is.list(cds$segments))
    ggchord_stop(caller, ": cds must be produced by build_ggchord_cds()")
  cds
}

ggchord_project_parent <- function(data, caller) {
  if ("parent_id" %in% names(data)) {
    out <- as.character(data$parent_id)
    if ("parent_ids" %in% names(data)) {
      if (!is.list(data$parent_ids) || any(lengths(data$parent_ids) != 1L) ||
          !identical(out, unname(vapply(data$parent_ids, as.character, character(1)))))
        ggchord_stop(caller, ": parent_id and single-valued parent_ids must agree")
    }
  } else if ("parent_ids" %in% names(data) && is.list(data$parent_ids) &&
      all(lengths(data$parent_ids) == 1L)) {
    out <- unname(vapply(data$parent_ids, as.character, character(1)))
  } else ggchord_stop(caller, ": each domain requires one explicit parent_id or parent_ids entry")
  ggchord_conversion_ids(out, caller)
}

ggchord_project_phase <- function(x, caller) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    if (any(!is.na(x) & !x %in% c("0", "1", "2", "."))) ggchord_stop(
      caller, ": GFF3 phase must be 0, 1, 2 or unknown '.'")
    x <- suppressWarnings(as.numeric(x))
  }
  x
}

# Expand an explicitly ordered nested CDS, never its intronic envelope.
ggchord_project_expand_cds <- function(input, caller) {
  pieces <- list()
  # Derive subsequent exon phases from the initial codon_start and the
  # transcription-ordered widths, before validating the expanded CDS.
  has_phase_col <- "phase" %in% names(input)
  has_cs_col <- "codon_start" %in% names(input)
  non_nested_phase <- rep(NA_real_, nrow(input))
  if (!has_phase_col && has_cs_col && nrow(input) > 0L) {
    fid_key <- if ("feature_id" %in% names(input)) as.character(input$feature_id) else as.character(seq_len(nrow(input)))
    is_nested_row <- if ("segments" %in% names(input)) {
      !vapply(input$segments, is.null, logical(1L))
    } else rep(FALSE, nrow(input))
    nn_idx <- which(!is_nested_row)
    if (length(nn_idx)) {
      by_fid <- split(nn_idx, fid_key[nn_idx])
      for (grp in by_fid) {
        ord <- if ("segment_order" %in% names(input) && !anyNA(input$segment_order[grp])) {
          grp[order(input$segment_order[grp])]
        } else {
          o <- order(input$start[grp], input$end[grp])
          if ("strand" %in% names(input) && identical(as.character(input$strand[grp[1L]]), "-")) o <- rev(o)
          grp[o]
        }
        starts <- ggchord_project_integer(input$start[ord], "start", caller)
        ends <- ggchord_project_integer(input$end[ord], "end", caller)
        cs <- input$codon_start[ord]
        initial <- ggchord_project_integer(cs[1L], "codon_start", caller) - 1
        supplied <- ggchord_project_integer(cs[!is.na(cs)], "codon_start", caller)
        if (any(supplied > 3)) ggchord_stop(caller, ": codon_start must be 1/2/3")
        if (any(ends < starts)) ggchord_stop(caller, ": CDS intervals must be ordered")
        before <- c(0, head(cumsum(ends - starts + 1), -1L))
        non_nested_phase[ord] <- (3 - ((before - initial) %% 3)) %% 3
      }
    }
  }
  for (i in seq_len(nrow(input))) {
    row <- input[i, , drop = FALSE]
    if (has_phase_col) row$phase <- ggchord_project_phase(row$phase, caller)
    nested <- if ("segments" %in% names(row)) row$segments[[1L]] else NULL
    if (is.null(nested)) {
      if (!has_phase_col) {
        if (!has_cs_col) ggchord_stop(caller, ": provide phase or codon_start explicitly")
        row$phase <- non_nested_phase[i]
      }
      row$.cds_source_row <- i
      row$.cds_source_segment <- 1L
      pieces[[length(pieces) + 1L]] <- row
      next
    }
    if (!is.data.frame(nested) || !nrow(nested)) ggchord_stop(caller, ": CDS segments must be nonempty data frames")
    ggchord_require_columns(nested, c("start", "end"), caller)
    # Expanding a nested table copies the parent row. Check any explicit
    # child key before that copy could silently replace a different source.
    if ("seq_id" %in% names(nested)) {
      id <- ggchord_conversion_ids(row$seq_id, caller)
      child <- nested[["seq_id"]]
      if (!is.atomic(child) || !is.null(dim(child)) ||
          any(!is.na(child) & as.character(child) != id))
        ggchord_stop(caller, ": nested segment seq_id conflicts with parent at input row ", i)
    }
    for (column in c("start", "end")) ggchord_project_integer(nested[[column]], column, caller)
    for (column in c("start", "end")) ggchord_project_integer(row[[column]], column, caller)
    if (row$start > row$end || any(nested$start > nested$end) ||
        any(nested$start < row$start | nested$end > row$end))
      ggchord_stop(caller, ": nested CDS segments must have ordered endpoints within the parent envelope")
    if ("segment_type" %in% names(nested) && any(nested$segment_type %in% "gap"))
      ggchord_stop(caller, ": CDS segments contain an explicit gap; supply only coding segments")
    if ("strand" %in% names(nested) && anyNA(nested$strand)) ggchord_stop(caller, ": nested CDS strands must be known")
    if ("strand" %in% names(nested) && any(as.character(nested$strand) != as.character(row$strand)))
      ggchord_stop(caller, ": nested CDS strand conflicts with parent")
    if ("segment_order" %in% names(nested)) {
      index <- ggchord_project_integer(nested$segment_order, "segment_order", caller)
      if (!setequal(index, seq_len(nrow(nested)))) ggchord_stop(caller, ": nested segment_order must identify each transcription-order segment once")
      source_index <- order(index)
    } else {
      source_index <- order(nested$start, nested$end)
      if (as.character(row$strand) == "-") source_index <- rev(source_index)
    }
    nested <- nested[source_index, , drop = FALSE]
    top_phase <- if ("phase" %in% names(row) && !is.na(row$phase)) row$phase else NULL
    if ("codon_start" %in% names(row) && !is.na(row$codon_start)) {
      start <- ggchord_project_integer(row$codon_start, "codon_start", caller)
      if (start > 3 || (!is.null(top_phase) && top_phase != start - 1))
        ggchord_stop(caller, ": codon_start must be 1/2/3 and agree with initial phase")
      top_phase <- start - 1
    }
    phase <- if ("phase" %in% names(nested)) ggchord_project_phase(nested$phase, caller) else rep(NA_real_, nrow(nested))
    if (!is.numeric(phase)) ggchord_stop(caller, ": nested phase must be numeric when supplied")
    if (is.na(phase[1L])) {
      if (is.null(top_phase)) ggchord_stop(caller, ": nested CDS needs explicit initial phase or codon_start")
      phase[1L] <- top_phase
    } else if (!is.null(top_phase) && phase[1L] != top_phase) ggchord_stop(caller, ": parent and initial segment phase disagree")
    width <- nested$end - nested$start + 1
    before <- c(0, head(cumsum(width), -1L))
    expected <- (3 - ((before - phase[1L]) %% 3)) %% 3
    expected[1L] <- phase[1L]
    phase[is.na(phase)] <- expected[is.na(phase)]
    for (j in seq_len(nrow(nested))) {
      out <- row; out$segments <- NULL
      out$start <- nested$start[j]; out$end <- nested$end[j]; out$phase <- phase[j]
      out$segment_order <- j
      out$.cds_source_row <- i; out$.cds_source_segment <- source_index[j]
      pieces[[length(pieces) + 1L]] <- out
    }
  }
  ggchord_rbind_fill(pieces)
}

# Source intervals are explicit domain pieces, not a bounding envelope.
ggchord_project_intervals <- function(row, caller) {
  out <- if ("segments" %in% names(row) && !is.null(row$segments[[1L]])) row$segments[[1L]] else
    data.frame(start = row$start, end = row$end)
  if (!is.data.frame(out) || !nrow(out)) ggchord_stop(caller, ": segments must be a nonempty data.frame")
  ggchord_require_columns(out, c("start", "end"), caller)
  if ("segment_type" %in% names(out)) out <- out[!is.na(out$segment_type) & out$segment_type != "gap", , drop = FALSE]
  if (!nrow(out)) ggchord_stop(caller, ": feature contains no domain segments")
  for (column in c("start", "end")) ggchord_project_integer(out[[column]], column, caller)
  out <- out[order(out$start), , drop = FALSE]
  if (any(out$start > out$end) || any(out$start < row$start | out$end > row$end) ||
      (nrow(out) > 1L && any(out$start[-1L] <= head(out$end, -1L))))
    ggchord_stop(caller, ": source segments must be disjoint and within the source interval")
  out
}

#' Build an explicit spliced CDS coordinate map
#'
#' Builds a mapping from observed protein residues to genomic coding bases.
#' CDS rows sharing `feature_id` form one coding model. Their genomic intervals
#' must be non-overlapping and have one sequence and known strand. Segments are
#' ordered in transcription direction, increasing on `+` and decreasing on `-`.
#' An explicit `segment_order` overrides genomic sorting, allowing a declared
#' circular-origin join. A `segments` list-column can declare `segment_order`
#' for transcription order, including reverse-strand and origin joins; otherwise
#' its pieces follow genomic strand order. Generic `segment_index` identifiers
#' are preserved as source metadata and do not define transcription order. Nested
#' phases may be supplied or derived from an explicit first phase or
#' `codon_start - 1`; no phase is guessed from the genomic envelope.
#' Trans-spliced models spanning different sequence IDs are rejected.
#'
#' GFF3 `phase` counts bases from a segment's biological 5-prime end to the
#' next codon boundary. Only the first phase is skipped; later phases validate
#' the accumulated coding length, retaining bases of codons split across exons.
#' `partial = "error"` rejects partial ends. Explicit `"trim"` permits a
#' nonzero first phase, partial-end flags and incomplete terminal codons, and
#' excludes bases without complete codons. Residue one then means the first
#' complete observed codon, not an inferred position in an unobserved protein.
#'
#' Optional `partial5`, `partial3`, `genetic_code`, and `protein_id` columns
#' must agree within each model. A nonzero initial phase requires partial5;
#' if absent it is recorded as partial5. A terminal remainder similarly records
#' partial3 unless a conflicting explicit flag is supplied. Genetic-code IDs
#' are retained as metadata: coordinate projection does not translate sequence,
#' identify stop codons, or infer a genetic code. `codon_count` includes any
#' source terminal stop codon. Frameshifts, ribosomal slippage and translation
#' exceptions or non-join location operators cannot be represented by a simple
#' triplet map and are rejected
#' when declared. No full protein length or identity is inferred.
#'
#' @param cds_data Data frame with `feature_id`, `seq_id`, ordered one-based
#'   inclusive `start`/`end`, `strand` (`+`/`-`) and GFF3 `phase` (0–2,
#'   numeric or literal text as returned by [read_gff3()]). `.` remains unknown;
#'   unknown initial phase requires explicit `codon_start` for nested CDS.
#'   If `type` is present, select CDS rows explicitly before building a map.
#'   Alternatively supply one row per CDS with a `segments` list-column and
#'   explicit initial `phase` or `codon_start` (1–3). Nested genomic pieces
#'   retain explicit `segment_order` when supplied and are never replaced by the
#'   parent's outer envelope.
#' @param genetic_code Optional positive integer code ID, scalar or named by
#'   CDS `feature_id`. Must agree with a supplied `genetic_code` column. Missing
#'   IDs remain unknown; they do not prevent coordinate-only projection.
#' @param partial `"error"` (default) or explicit `"trim"`.
#' @return A `ggchord_cds` list containing a `models` summary, transcription-
#'   ordered `segments` per feature, original `source_data` and provenance.
#'   Segment `cds_start`/`cds_end` identify complete-codon nucleotide positions;
#'   genomic coordinates and original row numbers remain available.
#' @seealso <https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md>
#' @md
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @examples
#' coding <- data.frame(feature_id="cds1", seq_id="A", start=1, end=9,
#'                      strand="+", phase=0)
#' cds <- build_ggchord_cds(coding, genetic_code=11)
#' cds$models
build_ggchord_cds <- function(cds_data, genetic_code = NULL, partial = "error") {

  caller <- "build_ggchord_cds()"
  if (is.data.frame(cds_data) && "domain_type" %in% names(cds_data) &&
      any(ggchord_is_point_domain(cds_data$domain_type)))
    ggchord_stop(caller, ": CDS models require domain_type = 'cell'")
  partial <- ggchord_match_arg(partial, c("error", "trim"))
  if (!is.data.frame(cds_data) || !nrow(cds_data)) ggchord_stop(caller, ": cds_data must be a nonempty data.frame")
  ggchord_require_columns(cds_data, c("feature_id", "seq_id", "start", "end", "strand"), caller)
  if ("type" %in% names(cds_data) && (anyNA(cds_data$type) || any(cds_data$type != "CDS")))
    ggchord_stop(caller, ": select CDS rows explicitly; noncoding feature envelopes are not coding models")
  if (anyNA(cds_data$strand) || any(!cds_data$strand %in% c("+", "-")))
    ggchord_stop(caller, ": CDS models require a known '+' or '-' strand")
  if ("location_operator" %in% names(cds_data) &&
      any(!is.na(cds_data$location_operator) & !cds_data$location_operator %in% c("join", "")))
    ggchord_stop(caller, ": only declared joined coding segments have a continuous observed-protein map")
  data <- ggchord_project_expand_cds(cds_data, caller)
  data$strand <- as.character(data$strand)
  data$feature_id <- ggchord_conversion_ids(data$feature_id, caller)
  data$seq_id <- ggchord_conversion_ids(data$seq_id, caller)
  for (name in c("start", "end")) data[[name]] <- ggchord_project_integer(data[[name]], name, caller)
  data$phase <- ggchord_project_integer(data$phase, "phase", caller, 0)
  if (any(data$phase > 2) || any(data$start > data$end) || anyNA(data$strand) ||
      any(!data$strand %in% c("+", "-"))) ggchord_stop(caller, ": ordered intervals, phase 0/1/2 and known strand are required")
  for (column in intersect(c("partial5", "partial3"), names(data))) {
    if (!is.logical(data[[column]]) || anyNA(data[[column]])) ggchord_stop(caller, ": ", column, " must be non-missing logical values")
  }
  for (column in intersect(c("transl_except", "translation_exception", "exception", "ribosomal_slippage", "frameshift"), names(data))) {
    declared <- vapply(data[[column]], function(value) {
      if (is.logical(value)) return(any(value, na.rm = TRUE))
      any(!is.na(value) & nzchar(as.character(value)) & !as.character(value) %in% c(".", "FALSE", "false", "0"))
    }, logical(1))
    if (any(declared)) ggchord_stop(caller, ": declared ", column, " cannot be represented by an ordinary triplet map")
  }
  ids <- unique(data$feature_id)
  if (!is.null(genetic_code)) {
    genetic_code <- ggchord_project_integer(genetic_code, "genetic_code", caller)
    if (is.null(names(genetic_code))) {
      if (length(genetic_code) != 1L) ggchord_stop(caller, ": genetic_code must be scalar or named for every CDS ID")
    } else if (anyNA(names(genetic_code)) || any(!nzchar(names(genetic_code))) ||
        anyDuplicated(names(genetic_code)) || any(!ids %in% names(genetic_code)))
      ggchord_stop(caller, ": genetic_code must be scalar or named for every CDS ID")
  }
  n_ids <- length(ids)
  segments <- setNames(vector("list", n_ids), ids)
  m_seq_id <- character(n_ids); m_strand <- character(n_ids)
  m_code <- rep(NA_real_, n_ids); m_init <- numeric(n_ids)
  m_p5 <- logical(n_ids); m_p3 <- logical(n_ids)
  m_tail <- numeric(n_ids); m_codons <- numeric(n_ids)
  m_src_rows <- vector("list", n_ids)
  has_prot_id <- "protein_id" %in% names(data)
  if (has_prot_id) m_prot_id <- rep(NA_character_, n_ids)
  has_seg_ord <- "segment_order" %in% names(data)
  has_p5 <- "partial5" %in% names(data)
  has_p3 <- "partial3" %in% names(data)
  has_gc <- "genetic_code" %in% names(data)
  gc_is_named <- !is.null(genetic_code) && !is.null(names(genetic_code))
  source_rows <- split(seq_len(nrow(data)), factor(data$feature_id, levels = ids))
  d_seq_id <- data$seq_id; d_strand <- data$strand
  d_start <- data$start; d_end <- data$end; d_phase <- data$phase
  d_src_row <- data$.cds_source_row; d_src_seg <- data$.cds_source_segment

  for (i in seq_len(n_ids)) {
    id <- ids[i]
    rows <- source_rows[[i]]
    nr <- length(rows)
    sids <- d_seq_id[rows]; strds <- d_strand[rows]
    if (nr > 1L && (any(sids != sids[1L]) || any(strds != strds[1L])))
      ggchord_stop(caller, ": CDS '", id, "' must have one sequence and strand")
    st_v <- d_start[rows]; en_v <- d_end[rows]; ph_v <- d_phase[rows]
    if (nr > 1L) {
      genomic <- order(st_v, en_v)
      if (any(st_v[genomic][-1L] <= head(en_v[genomic], -1L)))
        ggchord_stop(caller, ": overlapping CDS segments for '", id, "'")
      if (has_seg_ord && !all(is.na(data$segment_order[rows]))) {
        explicit <- ggchord_project_integer(data$segment_order[rows], "segment_order", caller)
        if (!setequal(explicit, seq_len(nr))) ggchord_stop(caller, ": segment_order must identify every CDS segment once")
        ord <- order(explicit)
      } else ord <- if (strds[1L] == "+") genomic else rev(genomic)
      rows <- rows[ord]; st_v <- st_v[ord]; en_v <- en_v[ord]; ph_v <- ph_v[ord]
    } else if (has_seg_ord && !all(is.na(data$segment_order[rows]))) {
      explicit <- ggchord_project_integer(data$segment_order[rows], "segment_order", caller)
      if (!setequal(explicit, 1L)) ggchord_stop(caller, ": segment_order must identify every CDS segment once")
    }
    width <- en_v - st_v + 1
    before <- if (nr == 1L) 0 else c(0, head(cumsum(width), -1L))
    initial <- ph_v[1L]
    if (nr > 1L) {
      expected <- (3 - ((before[-1L] - initial) %% 3)) %% 3
      if (any(ph_v[-1L] != expected)) ggchord_stop(caller,
        ": inconsistent phase continuity for CDS '", id, "'")
    }
    total <- sum(width) - initial
    if (total < 3) ggchord_stop(caller, ": CDS '", id, "' has no complete observed codon")
    tail_bases <- total %% 3
    uniq_val <- function(col_vec, cname, fallback) {
      vals <- col_vec[rows]
      if (nr == 1L) return(vals[1L])
      u <- unique(vals)
      if (length(u) != 1L) ggchord_stop(caller, ": ", cname, " must agree within CDS '", id, "'")
      u[1L]
    }
    partial5 <- if (has_p5) uniq_val(data$partial5, "partial5", initial != 0) else (initial != 0)
    partial3 <- if (has_p3) uniq_val(data$partial3, "partial3", tail_bases != 0) else (tail_bases != 0)
    if ((initial != 0 && !partial5) || (tail_bases != 0 && !partial3))
      ggchord_stop(caller, ": explicit complete-end flag conflicts with phase or remainder for '", id, "'")
    if (partial == "error" && (partial5 || partial3 || initial != 0 || tail_bases != 0))
      ggchord_stop(caller, ": partial CDS '", id, "'; use partial = 'trim' with observed-protein coordinates")
    code <- if (has_gc) uniq_val(data$genetic_code, "genetic_code", NA_real_) else NA_real_
    if (length(code) != 1L || (!is.na(code) && (!is.numeric(code) || !is.finite(code) || code < 1 || code != floor(code))))
      ggchord_stop(caller, ": genetic_code must be a positive integer or unknown")
    if (!is.null(genetic_code)) {
      supplied <- if (!gc_is_named) unname(genetic_code) else unname(genetic_code[id])
      if (!is.na(code) && code != supplied) ggchord_stop(caller, ": genetic_code conflicts with source for '", id, "'")
      code <- supplied
    }
    first <- pmax(before + 1, initial + 1)
    last <- pmin(before + width, initial + total - tail_bases)
    keep <- first <= last
    nk <- sum(keep)
    local_first <- first[keep] - before[keep] - 1
    local_last <- last[keep] - before[keep] - 1
    gs <- if (strds[1L] == "+") st_v[keep] + local_first else en_v[keep] - local_last
    ge <- if (strds[1L] == "+") st_v[keep] + local_last else en_v[keep] - local_first
    segments[[i]] <- list2DF(list(
      feature_id = rep.int(id, nk), seq_id = rep.int(sids[1L], nk), strand = rep.int(strds[1L], nk),
      segment_index = which(keep), start = gs, end = ge,
      cds_start = first[keep] - initial, cds_end = last[keep] - initial,
      phase = ph_v[keep], source_row = d_src_row[rows[keep]],
      source_segment_index = d_src_seg[rows[keep]]
    ))
    m_seq_id[i] <- sids[1L]; m_strand[i] <- strds[1L]
    m_code[i] <- code; m_init[i] <- initial
    m_p5[i] <- partial5; m_p3[i] <- partial3
    m_tail[i] <- tail_bases; m_codons[i] <- (total - tail_bases) / 3
    m_src_rows[[i]] <- unique(d_src_row[rows])
    if (has_prot_id) m_prot_id[i] <- as.character(uniq_val(data$protein_id, "protein_id", NA_character_))
  }
  model_cols <- list(
    feature_id = ids, seq_id = m_seq_id, strand = m_strand,
    genetic_code = m_code, initial_phase = m_init, partial5 = m_p5, partial3 = m_p3,
    terminal_bases = m_tail, codon_count = m_codons, source_rows = I(m_src_rows)
  )
  if (has_prot_id) model_cols$protein_id <- m_prot_id
  structure(list(models = list2DF(model_cols), segments = segments, source_data = cds_data, expanded_data = data,
    provenance = list(coordinate_system = "1-based-inclusive", partial = partial,
      source_import = attr(cds_data, "ggchord_import"), source_conversion = attr(cds_data, "ggchord_conversion"))),
    class = "ggchord_cds")
}

# Convert an inclusive observed coding-base interval to genomic pieces.
ggchord_project_genomic <- function(segment, lower, upper) {
  lo <- pmax(segment$cds_start, lower); hi <- pmin(segment$cds_end, upper)
  keep <- lo <= hi
  lo <- lo[keep]; hi <- hi[keep]
  nk <- length(lo)
  cs <- segment$cds_start[keep]
  from <- lo - cs; to <- hi - cs
  plus <- segment$strand[keep] == "+"
  st <- segment$start[keep]; en <- segment$end[keep]
  first <- ifelse(plus, st + from, en - from)
  last <- ifelse(plus, st + to, en - to)
  list2DF(list(
    start = pmin(first, last), end = pmax(first, last),
    segment_index = seq_len(nk), segment_type = rep.int("standard", nk),
    cds_start = lo, cds_end = hi, source_cds_row = segment$source_row[keep],
    source_cds_segment = segment$source_segment_index[keep]
  ))
}

#' Project protein domains or genomic features through a spliced CDS map
#'
#' Protein input uses one-based inclusive observed-residue coordinates. Genomic
#' output preserves exon gaps in `segments` and uses the parent's biological
#' strand; its outer envelope is not a claim that introns encode the domain.
#' The inverse projects only intersections with coding bases, reports excluded
#' bases, and uses the CDS feature ID as its protein coordinate namespace.
#' This namespace is not an inferred protein accession. Inputs may supply a
#' genomic `segments` list-column to describe disjoint genomic pieces.
#'
#' Each domain retains its explicit `feature_id`, single CDS parent, source
#' interval and source row. Source metadata survives with `source_` prefixes
#' on name conflicts. Multiple biological parents must be expanded explicitly
#' before projection. Unknown parent, intronic-only, out-of-range, reversed,
#' inconsistent-strand and ambiguous codon-boundary input produce errors.
#' `codon_boundary = "expand"` explicitly permits an inverse interval to cover
#' partial codons and reports this expansion; it does not modify source bases.
#' If supplied, `domain_type` must be `"cell"`.
#'
#' @param features Domain/feature data frame with `feature_id`, `parent_id`
#'   (or a single-valued `parent_ids` list-column), `start` and `end`.
#' @param cds A map from [build_ggchord_cds()].
#' @param from `"protein"` (default) or `"genome"`.
#' @param codon_boundary Inverse projection policy: `"error"` or `"expand"`.
#' @return Ordinary feature table with projected `seq_id`, `start`, `end`,
#'   `strand`, `directionality`, `segments`, parent IDs, genetic-code metadata,
#'   source coordinates and a `ggchord_projection` provenance attribute.
#' @md
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @examples
#' coding <- data.frame(feature_id="cds1", seq_id="A", start=1, end=9, strand="+", phase=0)
#' cds <- build_ggchord_cds(coding, genetic_code=11)
#' domain <- data.frame(feature_id="domain1", parent_id="cds1", start=2, end=3)
#' genomic <- project_ggchord_features(domain, cds, from="protein")
#' genomic
project_ggchord_features <- function(features, cds, from = "protein", codon_boundary = "error") {

  caller <- "project_ggchord_features()"
  feature_data <- features
  from <- ggchord_match_arg(from, c("protein", "genome"))
  codon_boundary <- ggchord_match_arg(codon_boundary, c("error", "expand"))
  cds <- ggchord_project_model(cds, caller)
  if (!is.data.frame(feature_data)) ggchord_stop(caller, ": feature_data must be a data.frame")
  ggchord_check_declared_domain(feature_data[["domain_type"]], "cell", caller)
  ggchord_require_columns(feature_data, c("feature_id", "start", "end"), caller)
  ids <- ggchord_conversion_ids(feature_data$feature_id, caller)
  parents <- ggchord_project_parent(feature_data, caller)
  for (name in c("start", "end")) ggchord_project_integer(feature_data[[name]], name, caller)
  if (any(feature_data$start > feature_data$end)) ggchord_stop(caller, ": feature intervals must be ordered")
  index <- match(parents, cds$models$feature_id)
  if (anyNA(index)) ggchord_stop(caller, ": unknown CDS parent: ", paste(unique(parents[is.na(index)]), collapse = ", "))
  source_rows <- if (from == "genome") split(seq_len(nrow(cds$expanded_data)),
    cds$expanded_data$feature_id)
  source_index <- if (from == "genome") match(parents, names(source_rows))
  segment_index <- match(parents, names(cds$segments))
  nf <- nrow(feature_data)
  if (nf == 0L) {
    out <- data.frame(feature_id = character(), parent_id = character(), seq_id = character(),
      start = numeric(), end = numeric(), strand = character(), directionality = character(),
      domain_type = character(), genetic_code = cds$models$genetic_code[integer()],
      source_start = feature_data$start, source_end = feature_data$end,
      source_coordinate_system = character(), source_row = integer(),
      excluded_bases = numeric(), codon_expanded = logical())
    out$parent_ids <- I(list()); out$segments <- I(list())
    extras <- feature_data[setdiff(names(feature_data), c("feature_id", "parent_id", "parent_ids"))]
    out <- ggchord_conversion_append(out, extras, prefix = "source_")$data
  } else {
    has_segs_col <- "segments" %in% names(feature_data)
    m_seq_id <- cds$models$seq_id; m_strand <- cds$models$strand
    m_codons <- cds$models$codon_count; m_gcode <- cds$models$genetic_code
    f_start <- feature_data$start; f_end <- feature_data$end
    out_seq_id <- character(nf); out_start <- numeric(nf); out_end <- numeric(nf)
    out_strand <- character(nf); out_excl <- numeric(nf); out_exp <- logical(nf)
    out_pieces <- vector("list", nf)
    for (i in seq_len(nf)) {
      mi <- index[i]
      segment <- cds$segments[[segment_index[i]]]
      excluded <- 0; expanded <- FALSE
      if (has_segs_col) {
        original <- feature_data[i, , drop = FALSE]
        intervals <- ggchord_project_intervals(original, caller)
      } else {
        intervals <- NULL
      }
      if (from == "protein") {
        if (f_end[i] > m_codons[mi]) ggchord_stop(caller, ": protein interval exceeds complete observed codons for '", parents[i], "'")
        if (is.null(intervals) || nrow(intervals) == 1L) {
          lo_i <- if (is.null(intervals)) f_start[i] else intervals$start[1L]
          hi_i <- if (is.null(intervals)) f_end[i] else intervals$end[1L]
          pieces <- ggchord_project_genomic(segment, (lo_i - 1) * 3 + 1, hi_i * 3)
        } else {
          pieces <- ggchord_rbind_fill(lapply(seq_len(nrow(intervals)), function(j)
            ggchord_project_genomic(segment, (intervals$start[j] - 1) * 3 + 1, intervals$end[j] * 3)))
          pieces$segment_index <- seq_len(nrow(pieces))
        }
        out_seq_id[i] <- m_seq_id[mi]; out_strand[i] <- m_strand[mi]
        out_start[i] <- min(pieces$start); out_end[i] <- max(pieces$end)
        out_pieces[[i]] <- pieces
      } else {
        original <- feature_data[i, , drop = FALSE]
        if (is.null(intervals)) intervals <- list2DF(list(start = f_start[i], end = f_end[i]))
        rows <- source_rows[[source_index[i]]]
        if (f_start[i] < min(cds$expanded_data$start[rows]) ||
            f_end[i] > max(cds$expanded_data$end[rows]))
          ggchord_stop(caller, ": genomic interval lies outside its CDS parent envelope")
        if ("seq_id" %in% names(feature_data) && (is.na(feature_data$seq_id[i]) || as.character(feature_data$seq_id[i]) != m_seq_id[mi]))
          ggchord_stop(caller, ": genomic sequence does not match its CDS parent")
        if ("strand" %in% names(feature_data) && !as.character(feature_data$strand[i]) %in% c(m_strand[mi], ".", "*"))
          ggchord_stop(caller, ": genomic strand conflicts with its CDS parent")
        coding_a <- list(); coding_b <- list()
        for (j in seq_len(nrow(intervals))) {
          lo <- pmax(segment$start, intervals$start[j]); hi <- pmin(segment$end, intervals$end[j])
          keep <- lo <= hi
          if (!any(keep)) next
          plus <- segment$strand[keep] == "+"
          cs <- segment$cds_start[keep]; xs <- segment$start[keep]; xe <- segment$end[keep]
          a <- ifelse(plus, cs + lo[keep] - xs, cs + xe - hi[keep])
          b <- ifelse(plus, cs + hi[keep] - xs, cs + xe - lo[keep])
          coding_a[[length(coding_a) + 1L]] <- a
          coding_b[[length(coding_b) + 1L]] <- b
        }
        if (!length(coding_a)) ggchord_stop(caller, ": genomic feature has no complete-codon CDS overlap")
        ca <- unlist(coding_a, use.names = FALSE); cb <- unlist(coding_b, use.names = FALSE)
        ord_c <- order(ca); ca <- ca[ord_c]; cb <- cb[ord_c]
        breaks <- c(TRUE, ca[-1L] > head(cb, -1L) + 1)
        groups <- split(seq_along(ca), cumsum(breaks))
        lower_nt <- vapply(groups, function(g) min(ca[g]), numeric(1))
        upper_nt <- vapply(groups, function(g) max(cb[g]), numeric(1))
        expanded <- any((lower_nt - 1) %% 3 != 0 | upper_nt %% 3 != 0)
        if (expanded && codon_boundary == "error") ggchord_stop(caller, ": genomic interval splits a codon; choose codon_boundary = 'expand' explicitly")
        lower_aa <- floor((lower_nt - 1) / 3) + 1; upper_aa <- ceiling(upper_nt / 3)
        aa_groups <- cumsum(c(TRUE, lower_aa[-1L] > head(cummax(upper_aa), -1L) + 1))
        aa_indices <- split(seq_along(lower_aa), aa_groups)
        lower_aa <- vapply(aa_indices, function(g) min(lower_aa[g]), numeric(1))
        upper_aa <- vapply(aa_indices, function(g) max(upper_aa[g]), numeric(1))
        out_pieces[[i]] <- list2DF(list(
          start = unname(lower_aa), end = unname(upper_aa),
          segment_index = seq_along(aa_indices),
          segment_type = rep.int("standard", length(aa_indices))
        ))
        out_excl[i] <- sum(intervals$end - intervals$start + 1) - sum(cb - ca + 1)
        out_exp[i] <- expanded
        out_seq_id[i] <- parents[i]; out_strand[i] <- "."
        out_start[i] <- min(lower_aa); out_end[i] <- max(upper_aa)
      }
    }
    out_dir <- ifelse(out_strand == "+", "forward", ifelse(out_strand == "-", "reverse", "none"))
    out <- list2DF(list(
      feature_id = ids, parent_id = parents, seq_id = out_seq_id,
      start = out_start, end = out_end, strand = out_strand,
      directionality = out_dir,
      domain_type = rep.int("cell", nf),
      genetic_code = m_gcode[index],
      source_start = f_start, source_end = f_end,
      source_coordinate_system = rep.int(
        if (from == "protein") "observed-protein-1-based-inclusive" else "genome-1-based-inclusive", nf),
      source_row = seq_len(nf),
      excluded_bases = out_excl,
      codon_expanded = out_exp,
      parent_ids = I(as.list(parents)),
      segments = I(out_pieces)
    ))
    extras <- feature_data[setdiff(names(feature_data), c("feature_id", "parent_id", "parent_ids"))]
    out <- ggchord_conversion_append(out, extras, prefix = "source_")$data
  }
  rownames(out) <- NULL
  attr(out, "ggchord_projection") <- list(from = from, coordinate_system = "1-based-inclusive",
    models = cds$models, cds_provenance = cds$provenance, source_import = attr(feature_data, "ggchord_import"),
    source_conversion = attr(feature_data, "ggchord_conversion"), source_projection = attr(feature_data, "ggchord_projection"))
  ggchord_mark_table(out, "feature")
}

#' Project explicitly ungapped protein links to genomic coding segments
#'
#' Splits paired protein intervals wherever either CDS crosses a segment
#' boundary, retaining query/subject roles and genomic endpoint directions.
#' This is a codon-coordinate correspondence, not a new nucleotide alignment.
#' Source protein identity and length remain prefixed metadata and are never
#' emitted as nucleotide `identity_pct` or `alignment_length`. General gapped
#' alignments require explicit per-column alignment information and cannot be
#' projected by this endpoint-only helper.
#' Any supplied `domain_type` or `domain_type2` must be
#' `"cell"` for the input discrete residue coordinates.
#' Relative direction in the input describes the protein coordinates. This
#' helper supports forward residue correspondence (`same`, `forward`, `+`,
#' or `1`, or no explicit direction evidence). Reverse correspondence and
#' invalid direction codes are rejected. The returned genomic `direction`
#' is determined by the CDS strands, with the original `direction`, when
#' supplied, retained as `source_direction`.
#'
#' @param links Data frame with `feature_id`, `feature_id2` identifying CDS
#'   models and ordered inclusive protein `start`, `end`, `start2`, `end2`.
#'   Query and subject residue spans must be equal. If present, `gapopen` must
#'   be zero and `alignment_length` must equal this residue span.
#' @param cds A map from [build_ggchord_cds()].
#' @param ungapped Must explicitly be `TRUE`, confirming an ungapped residue
#'   correspondence rather than inferring it from equal endpoint spans.
#' @return A paired genomic interval table with CDS parent IDs, source row,
#'   piece number, genomic strands, `projected_bases`, source-prefixed input
#'   metadata and projection provenance. No alignment identity is computed.
#' @md
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @examples
#' coding <- data.frame(feature_id=c("ca","cb"), seq_id=c("A","B"),
#'   start=c(1,10), end=c(9,18), strand=c("+","-"), phase=0)
#' cds <- build_ggchord_cds(coding, genetic_code=11)
#' protein_links <- data.frame(feature_id = "ca", feature_id2 = "cb",
#'   start=1, end=3, start2=1, end2=3, direction="same")
#' project_ggchord_links(protein_links, cds, ungapped=TRUE)
project_ggchord_links <- function(links, cds, ungapped = FALSE) {

  caller <- "project_ggchord_links()"
  link_data <- links
  cds <- ggchord_project_model(cds, caller)
  if (!isTRUE(ungapped)) ggchord_stop(caller, ": set ungapped = TRUE only for a known ungapped residue correspondence")
  if (!is.data.frame(link_data)) ggchord_stop(caller, ": link_data must be a data.frame")
  for (column in c("domain_type", "domain_type2"))
    ggchord_check_declared_domain(link_data[[column]], "cell", caller, column)
  required <- c("feature_id", "feature_id2", "start", "end", "start2", "end2")
  ggchord_require_columns(link_data, required, caller)
  for (name in c("start", "end", "start2", "end2")) ggchord_project_integer(link_data[[name]], name, caller)
  qids <- ggchord_conversion_ids(link_data$feature_id, caller)
  sids <- ggchord_conversion_ids(link_data$feature_id2, caller)
  qi <- match(qids, cds$models$feature_id); si <- match(sids, cds$models$feature_id)
  if (anyNA(qi) || anyNA(si)) ggchord_stop(caller, ": unknown CDS parent in feature_id/feature_id2")
  width <- link_data$end - link_data$start + 1
  if (any(width < 1 | link_data$end2 < link_data$start2 | width != link_data$end2 - link_data$start2 + 1) ||
      any(link_data$end > cds$models$codon_count[qi] | link_data$end2 > cds$models$codon_count[si]))
    ggchord_stop(caller, ": ordered equal residue spans within observed CDS codons are required")
  # Validate the source AA correspondence before deriving the target BP
  # direction. A display uncertainty flag cannot erase a declared reversal.
  source_direction <- ggchord_link_orientation(
    link_data[intersect(c("direction", "strand", "strand2"), names(link_data))], caller)
  if (any(source_direction == "opposite"))
    ggchord_stop(caller, ": reverse ungapped protein residue correspondence is not supported")
  for (name in intersect(c("alignment_length", "gapopen"), names(link_data))) {
    values <- link_data[[name]]
    if (!is.numeric(values) || any(!is.finite(values)) ||
        any(values != if (name == "alignment_length") width else 0))
      ggchord_stop(caller, ": source ", name, " conflicts with ungapped residue spans")
  }
  nl <- nrow(link_data)
  position <- function(segment, offset) {
    idx <- which(segment$cds_start <= offset & segment$cds_end >= offset)
    if (length(idx) != 1L) ggchord_stop(caller, ": coding position is not represented uniquely")
    if (segment$strand[idx] == "+") segment$start[idx] + offset - segment$cds_start[idx]
    else segment$end[idx] - offset + segment$cds_start[idx]
  }
  m_seq <- cds$models$seq_id; m_str <- cds$models$strand
  q_seg_idx <- match(qids, names(cds$segments))
  s_seg_idx <- match(sids, names(cds$segments))
  cap <- max(nl, 16L)
  p_src_row <- integer(cap); p_piece <- integer(cap)
  p_st <- numeric(cap); p_en <- numeric(cap)
  p_st2 <- numeric(cap); p_en2 <- numeric(cap)
  p_bases <- numeric(cap)
  n_out <- 0L
  for (i in seq_len(nl)) {
    q <- cds$segments[[q_seg_idx[i]]]; s <- cds$segments[[s_seg_idx[i]]]
    q0 <- (link_data$start[i] - 1) * 3 + 1; s0 <- (link_data$start2[i] - 1) * 3 + 1
    span <- width[i] * 3
    if (nrow(q) == 1L && nrow(s) == 1L) {
      cuts <- c(0, span)
    } else {
      cuts <- sort(unique(c(0, span, q$cds_end - q0 + 1, s$cds_end - s0 + 1)))
      cuts <- cuts[cuts >= 0 & cuts <= span]
    }
    np_i <- length(cuts) - 1L
    if (n_out + np_i > cap) {
      cap <- max(cap * 2L, n_out + np_i)
      length(p_src_row) <- cap; length(p_piece) <- cap
      length(p_st) <- cap; length(p_en) <- cap
      length(p_st2) <- cap; length(p_en2) <- cap; length(p_bases) <- cap
    }
    for (j in seq_len(np_i)) {
      lower <- cuts[j]; upper <- cuts[j + 1L] - 1
      n_out <- n_out + 1L
      p_src_row[n_out] <- i
      p_piece[n_out] <- j
      p_st[n_out] <- position(q, q0 + lower)
      p_en[n_out] <- position(q, q0 + upper)
      p_st2[n_out] <- position(s, s0 + lower)
      p_en2[n_out] <- position(s, s0 + upper)
      p_bases[n_out] <- upper - lower + 1
    }
  }
  if (n_out > 0L) {
    sel <- seq_len(n_out)
    sr <- p_src_row[sel]
    q_i <- qi[sr]; s_i <- si[sr]
    out <- list2DF(list(
      seq_id = m_seq[q_i], seq_id2 = m_seq[s_i],
      start = p_st[sel], end = p_en[sel],
      start2 = p_st2[sel], end2 = p_en2[sel],
      feature_id = qids[sr], feature_id2 = sids[sr],
      domain_type = rep.int("cell", n_out),
      strand = m_str[q_i], strand2 = m_str[s_i],
      source_row = sr, projection_piece = p_piece[sel],
      projected_bases = p_bases[sel],
      orientation_known = rep.int(TRUE, n_out),
      direction = ifelse(m_str[q_i] == m_str[s_i], "same", "reverse")
    ))
    extra_cols <- setdiff(names(link_data), c("feature_id", "feature_id2"))
    if (length(extra_cols)) {
      extras <- link_data[sr, extra_cols, drop = FALSE]
      names(extras) <- paste0("source_", extra_cols)
      out <- ggchord_conversion_append(out, extras, prefix = "source_")$data
    }
  } else out <- data.frame(
    seq_id = character(), seq_id2 = character(), start = numeric(), end = numeric(),
    start2 = numeric(), end2 = numeric(), feature_id = character(), feature_id2 = character(),
    domain_type = character(), strand = character(), strand2 = character(), source_row = integer(),
    projection_piece = integer(), projected_bases = numeric(), orientation_known = logical(),
    direction = character())
  rownames(out) <- NULL
  out <- ggchord_order_link_endpoints(out, caller)
  if (!"source_row" %in% names(out)) out$source_row <- integer()
  out$source_members <- I(lapply(out$source_row, function(i) {
    if (is.null(link_data$source_members)) i else link_data$source_members[[i]]
  }))
  out$piece_index <- out$projection_piece %||% integer()
  attr(out, "ggchord_projection") <- list(from = "ungapped-protein-correspondence",
    coordinate_system = "1-based-inclusive", models = cds$models, cds_provenance = cds$provenance,
    source_import = attr(link_data, "ggchord_import"), source_conversion = attr(link_data, "ggchord_conversion"))
  ggchord_mark_table(out, "interval_link")
}
