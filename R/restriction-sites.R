# Restriction pattern parsing, searching, filtering and rendering.

ggchord_iupac_regex <- function(motif) {
  code <- c(A="A", C="C", G="G", T="T", R="[AG]", Y="[CT]",
    S="[GC]", W="[AT]", K="[GT]", M="[AC]", B="[CGT]",
    D="[AGT]", H="[ACT]", V="[ACG]", N="[ACGT]")
  chars <- strsplit(toupper(motif), "", fixed = TRUE)[[1L]]
  if (any(!chars %in% names(code))) ggchord_stop("Restriction motifs may contain only IUPAC DNA symbols")
  paste0(unname(code[chars]), collapse = "")
}

ggchord_reverse_complement <- function(sequence) {
  code <- c(A="T", C="G", G="C", T="A", R="Y", Y="R", S="S", W="W",
            K="M", M="K", B="V", D="H", H="D", V="B", N="N")
  chars <- strsplit(toupper(sequence), "", fixed = TRUE)[[1L]]
  if (any(!chars %in% names(code))) ggchord_stop("DNA text may contain only IUPAC DNA symbols")
  paste0(rev(unname(code[chars])), collapse = "")
}

ggchord_restriction_match_starts <- function(search, query, max_start) {
  m <- nchar(query)
  runs <- gregexpr("[ACGT]+", query, perl=TRUE)[[1L]]
  run_lengths <- attr(runs,"match.length")
  if (length(runs)==1L && runs[1L]<0L) {
    hits <- gregexpr(paste0("(?=",ggchord_iupac_regex(query),")"),search,perl=TRUE)[[1L]]
    if (length(hits)==1L && hits[1L]<0L) return(integer())
    return(hits[hits<=max_start])
  }
  chosen <- which.max(run_lengths)
  anchor_start <- runs[chosen]; anchor <- substr(
    query,anchor_start,anchor_start+run_lengths[chosen]-1L
  )
  # gregexpr(..., fixed = TRUE) consumes a match, so overlapping anchors such
  # as GGG in GGGG were previously skipped.  A zero-width look-ahead retains
  # every possible anchor start while keeping the inexpensive fixed anchor.
  hits <- gregexpr(paste0("(?=", anchor, ")"), search, perl=TRUE)[[1L]]
  if (length(hits)==1L && hits[1L]<0L) return(integer())
  if (run_lengths[chosen] == m) return(hits[hits <= max_start])
  starts <- unique(hits-anchor_start+1L)
  starts <- starts[starts>=1L & starts<=max_start]
  if (!length(starts)) return(integer())
  candidates <- substring(search,starts,starts+m-1L)
  starts[grepl(paste0("^",ggchord_iupac_regex(query),"$"),candidates,perl=TRUE)]
}

ggchord_parse_rebase <- function(path) {
  required <- c("VERSION", "embossa_e.txt", "embossa_r.txt", "embossa_s.txt")
  missing <- required[!file.exists(file.path(path, required))]
  if (length(missing)) ggchord_stop("REBASE directory is missing: ", paste(missing, collapse = ", "))
  version_text <- trimws(readLines(file.path(path, "VERSION"), warn = FALSE)[1L])
  version <- sub("^.*?([0-9]+).*$", "\\1", version_text)
  if (!nzchar(version)) ggchord_stop("Cannot parse REBASE VERSION")

  enzyme_lines <- readLines(file.path(path, "embossa_e.txt"), warn = FALSE)
  source_rows <- which(nzchar(trimws(enzyme_lines)) & !grepl("^#", enzyme_lines))
  fields <- strsplit(trimws(enzyme_lines[source_rows]), "[[:space:]]+")
  if (any(lengths(fields) != 9L)) ggchord_stop("Invalid embossa_e.txt row width")
  mat <- do.call(rbind, fields)
  source_motif <- mat[,2L]
  defs <- data.frame(
    pattern_id = sprintf("rebase%s:e:%06d", version, source_rows),
    pattern_source_row = source_rows,
    enzyme = mat[,1L], motif = toupper(source_motif),
    source_motif = source_motif,
    motif_length = as.integer(mat[,3L]), ncuts = as.integer(mat[,4L]),
    blunt = as.logical(as.integer(mat[,5L])),
    cut_offset_1 = as.integer(mat[,6L]), cut_offset_2 = as.integer(mat[,7L]),
    cut_offset_3 = as.integer(mat[,8L]), cut_offset_4 = as.integer(mat[,9L]),
    stringsAsFactors = FALSE
  )
  if (any(nchar(defs$motif) != defs$motif_length) ||
      any(!defs$ncuts %in% c(0L,1L,2L,4L))) {
    ggchord_stop("Invalid REBASE pattern lengths or cut counts")
  }
  # Note: In EMBOSS embossa_e.txt, lowercase recognition sequences denote
  # non-commercial availability, NOT reversed cleavage orientation; cut offsets
  # in columns 6-9 are always ordered (top1, bot1, top2, bot2).

  supplier_lines <- readLines(file.path(path, "embossa_s.txt"), warn = FALSE)
  supplier_lines <- supplier_lines[nzchar(trimws(supplier_lines)) & !grepl("^#", supplier_lines)]
  supplier_code <- sub("[[:space:]].*$", "", supplier_lines)
  supplier_name <- sub("^[^[:space:]]+[[:space:]]+", "", supplier_lines)
  supplier_map <- setNames(supplier_name, supplier_code)

  ref_lines <- readLines(file.path(path, "embossa_r.txt"), warn = FALSE)
  ref_lines <- ref_lines[!grepl("^#", ref_lines)]
  while (length(ref_lines) && !nzchar(trimws(ref_lines[1L]))) ref_lines <- ref_lines[-1L]
  blocks <- list(); current <- character()
  for (line in ref_lines) {
    if (identical(line, "//")) {
      blocks[[length(blocks)+1L]] <- current; current <- character()
    } else current <- c(current, line)
  }
  info <- lapply(blocks, function(x) {
    codes <- if (length(x) >= 6L) strsplit(trimws(x[6L]), "", fixed=TRUE)[[1L]] else character()
    codes <- codes[nzchar(codes)]
    data.frame(
      enzyme=x[1L], organism=if (length(x)>=2L) x[2L] else "",
      supplier_codes=paste(codes, collapse=""),
      suppliers=paste(unname(supplier_map[codes]), collapse="; "),
      commercial=length(codes)>0L, stringsAsFactors=FALSE
    )
  })
  info <- if (length(info)) do.call(rbind, info) else data.frame()
  matched <- match(defs$enzyme, info$enzyme)
  defs$organism <- info$organism[matched]
  defs$supplier_codes <- info$supplier_codes[matched]
  defs$suppliers <- info$suppliers[matched]
  defs$commercial <- info$commercial[matched]
  defs$commercial[is.na(defs$commercial)] <- FALSE

  equivalence_path <- file.path(path, "misc", "embossre.equ")
  preferred <- setNames(character(), character())
  if (file.exists(equivalence_path)) {
    equivalence_lines <- readLines(equivalence_path, warn = FALSE)
    equivalence_lines <- equivalence_lines[
      nzchar(trimws(equivalence_lines)) & !grepl("^#", equivalence_lines)
    ]
    equivalence_fields <- strsplit(trimws(equivalence_lines), "[[:space:]]+")
    if (any(lengths(equivalence_fields) != 2L)) {
      ggchord_stop("Invalid misc/embossre.equ row width")
    }
    equivalence <- do.call(rbind, equivalence_fields)
    preferred <- setNames(equivalence[, 2L], equivalence[, 1L])
  }
  mapped <- unname(preferred[defs$enzyme])
  defs$preferred_enzyme <- ifelse(is.na(mapped), defs$enzyme, mapped)
  defs$is_preferred_enzyme <- defs$enzyme == defs$preferred_enzyme
  defs$database_version <- version
  defs$source <- paste0("REBASE ", version)
  rownames(defs) <- NULL
  defs
}

ggchord_builtin_rebase <- function() {
  if (!exists("ggchord_rebase_database", inherits = TRUE)) {
    ggchord_stop("The internal REBASE database is missing; reinstall ggchord")
  }
  get("ggchord_rebase_database", inherits = TRUE)
}

# Source-backed methylation sensitivities used by the generic site-status
# evaluator.  This is enzyme metadata, never a plasmid/name rendering special
# case. Unknown enzymes remain unknown rather than being guessed.
ggchord_restriction_methylation_sensitivity <- function() {
  data.frame(
    enzyme = "PflMI", blocked_by = "Dcm", methylation_motif = "CCWGG",
    sensitivity_source = paste0(
      "https://www.snapgene.com/plasmids/fluorescent_protein_genes_and_plasmids/",
      "DsRed-Express"
    ),
    stringsAsFactors = FALSE
  )
}

ggchord_normalize_restriction_patterns <- function(patterns) {
  if (is.character(patterns) && length(patterns)) {
    if (is.null(names(patterns)) || anyNA(names(patterns)) ||
        any(!nzchar(names(patterns)))) {
      ggchord_stop("Named custom motifs must use enzyme names")
    }
    patterns <- data.frame(
      enzyme = names(patterns), motif = unname(patterns),
      stringsAsFactors = FALSE
    )
  }
  ggchord_require_columns(patterns,c("enzyme","motif"),"restriction patterns")
  out <- as.data.frame(patterns,stringsAsFactors=FALSE)
  if (!"pattern_id"%in%names(out)) out$pattern_id <- sprintf("custom:%06d",seq_len(nrow(out)))
  if (!"pattern_source_row"%in%names(out)) out$pattern_source_row <- seq_len(nrow(out))
  if (!"motif_length"%in%names(out)) out$motif_length <- nchar(out$motif)
  if (!"ncuts"%in%names(out)) out$ncuts <- 0L
  has_blunt <- "blunt" %in% names(out)
  if (!has_blunt) out$blunt <- FALSE
  if (all(c("cut_top","cut_bottom")%in%names(out))) {
    out$cut_offset_1 <- out$cut_top; out$cut_offset_2 <- out$cut_bottom
    out$ncuts[out$ncuts==0L] <- 2L
    if (!has_blunt) {
      out$blunt <- !is.na(out$cut_offset_1) & !is.na(out$cut_offset_2) &
        out$cut_offset_1 != 0 & out$cut_offset_1 == out$cut_offset_2
    }
  }
  for(i in 1:4){nm<-paste0("cut_offset_",i);if(!nm%in%names(out))out[[nm]]<-0L}
  defaults <- list(source_motif=out$motif,organism=NA_character_,
    supplier_codes=NA_character_,suppliers=NA_character_,commercial=FALSE,
    preferred_enzyme=out$enzyme,is_preferred_enzyme=TRUE,
    database_version="custom",source="custom", blocked_by=NA_character_,
    methylation_motif=NA_character_, sensitivity_source=NA_character_,
    methylation_status=NA_character_, display_warning=NA_character_)
  for(nm in names(defaults))if(!nm%in%names(out))out[[nm]]<-defaults[[nm]]
  sensitivity <- ggchord_restriction_methylation_sensitivity()
  sensitivity_row <- match(out$enzyme, sensitivity$enzyme)
  for (nm in c("blocked_by", "methylation_motif", "sensitivity_source")) {
    missing_value <- is.na(out[[nm]]) | !nzchar(as.character(out[[nm]]))
    fill <- sensitivity[[nm]][sensitivity_row]
    use <- missing_value & !is.na(fill)
    out[[nm]][use] <- fill[use]
  }
  out$enzyme<-as.character(out$enzyme);out$motif<-toupper(as.character(out$motif))
  if(anyNA(out$enzyme)||any(!nzchar(out$enzyme))||anyNA(out$motif)||
     any(!nzchar(out$motif))||anyDuplicated(out$pattern_id))
    ggchord_stop("Restriction patterns require non-empty enzymes, motifs, and unique pattern_id values")
  out$pattern_id <- as.character(out$pattern_id)
  out$pattern_source_row <- as.integer(out$pattern_source_row)
  out$motif_length <- as.integer(out$motif_length)
  out$ncuts <- as.integer(out$ncuts)
  out$blunt <- as.logical(out$blunt)
  if (anyNA(out$pattern_source_row) || any(out$pattern_source_row < 1L) ||
      anyNA(out$motif_length) || any(out$motif_length != nchar(out$motif)) ||
      anyNA(out$ncuts) || any(!out$ncuts %in% c(0L, 1L, 2L, 4L)) ||
      anyNA(out$blunt)) {
    ggchord_stop(
      "Restriction patterns require valid source rows, motif lengths, ",
      "ncuts (0, 1, 2, or 4), and blunt flags"
    )
  }
  for (i in 1:4) {
    nm <- paste0("cut_offset_", i)
    out[[nm]] <- as.numeric(out[[nm]])
    if (any(!is.finite(out[[nm]]) | out[[nm]] != floor(out[[nm]]))) {
      ggchord_stop("Restriction cut offsets must contain finite exact integers")
    }
  }
  if (!isTRUE(attr(out, "ggchord_motifs_validated", exact = TRUE))) {
    if (any(!grepl("^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$", out$motif, perl = TRUE))) {
      ggchord_stop("Restriction motifs may contain only IUPAC DNA symbols")
    }
    attr(out, "ggchord_motifs_validated") <- TRUE
  }
  out
}

.ggchord_rebase_cache <- new.env(parent = emptyenv())

ggchord_prepared_builtin_rebase <- function() {
  cached <- .ggchord_rebase_cache$defs
  if (!is.null(cached)) return(cached)
  defs <- ggchord_normalize_restriction_patterns(ggchord_builtin_rebase())
  motifs <- defs$motif
  rcs <- vapply(motifs, ggchord_reverse_complement, character(1L), USE.NAMES = FALSE)
    # Palindromic sequence alone is insufficient for strand deduplication:
    # asymmetric cleavage (e.g. Type IIS / 1-cut nickases / asymmetric 4-cutters)
    # produces distinct cuts on the '-' strand.
    mlens_p <- nchar(motifs)
    nc_p <- defs$ncuts
    c1 <- as.numeric(defs$cut_offset_1); c2 <- as.numeric(defs$cut_offset_2)
    c3 <- as.numeric(defs$cut_offset_3); c4 <- as.numeric(defs$cut_offset_4)
    b1 <- ifelse(c1 > 0, c1, c1 + 1); b2 <- ifelse(c2 > 0, c2, c2 + 1)
    b3 <- ifelse(c3 > 0, c3, c3 + 1); b4 <- ifelse(c4 > 0, c4, c4 + 1)
    k1p <- nc_p > 0L & c1 != 0; k2p <- nc_p > 0L & c2 != 0
    is_sym <- (rcs == motifs) & (
      nc_p == 0L |
      (nc_p == 2L & k1p & k2p & (b1 + b2 == mlens_p)) |
      (nc_p == 4L & ((b1 + b2 == mlens_p & b3 + b4 == mlens_p) |
                     (b1 + b4 == mlens_p & b2 + b3 == mlens_p)))
    )
    attr(defs, "ggchord_rc") <- rcs
    attr(defs, "ggchord_palindrome") <- is_sym
  .ggchord_rebase_cache$defs <- defs
  defs
}

#' Find restriction pattern matches and cleavage coordinates
#'
#' @param sequence DNA text, a named character vector, or a data frame with
#' `seq_id` and `sequence`.
#' @param enzymes Optional character vector of enzyme names.
#' @param patterns Optional custom definitions.
#' @param circular Allow recognition and cleavage coordinates to wrap origin.
#' @param database Optional parsed pattern database.
#' @param methylation Methylation context reported with the match. One of
#'   `"unknown"` (default), `"none"` or `"dam_dcm"`.
#'   Under `"dam_dcm"`, inferred status uses a declared Dam/Dcm sensitivity
#'   motif overlapping the recognition site. This is a context-based prediction,
#'   not a measurement of methylation at a specific base. Missing or
#'   unsupported sensitivity rules leave the inferred status unknown.
#' @return One row per cleavage event, with two rows for a four-cut pattern
#'   match sharing `match_id` and having distinct `site_id` and `cut_pair`
#'   values. Plotting columns come first. `pos` is
#'   the first recognized residue (one-based). `cut_top` and `cut_bottom`
#'   give the number of bases before each strand's boundary, or `NA` when
#'   unknown. `recognition_start` and `recognition_end` describe the matched
#'   span. The `location_kind` column declares a cut so [geom_feature()] can
#'   draw the complete table directly.
#'   Methylation-aware columns include `methylation_status`, `blocked_by`,
#'   `display_warning`, `methylation_motif`, and `sensitivity_source`.
#'   `position` and `display_position` use the first available cleavage
#'   boundary of the event (top, then bottom), or `NA` if neither is known.
#'   Patterns without declared cuts (`ncuts = 0`) use the recognition start.
#'   `cut_status` and `cut_out_of_bounds` distinguish known and unavailable
#'   boundaries, including those outside a linear reference.
#'   `enzyme_site_count` records the number of distinct cleavage/display
#'   positions for that enzyme on the complete supplied sequence. Unavailable
#'   positions are excluded, and coincident positions count once, even across
#'   different matches or cut pairs. This count is stable after display
#'   filtering. For an exactly recognized bundled
#'   reference sequence, the `reference_enzyme_profiles` attribute records its
#'   saved display set for use by [filter_restriction_sites()].
#' @seealso \code{\link{ggchord_data_contract}}
#' @export
#' @examples
#' target <- c(A = "ACGGAATTCGTT")
#' found <- find_restriction_sites(target, enzymes = "EcoRI", circular = FALSE)
#' ref <- as_ggchord_seq(data.frame(seq_id = "A", length = nchar(target)), seq_unit = "bp")
#' ggchord(ref, aes(seq_id = seq_id, length = length)) +
#'   geom_seq() +
#'   geom_cuts(aes(seq_id = seq_id, boundary = cut_top, boundary2 = cut_bottom), data = found) +
#'   coord_collinear()
find_restriction_sites <- function(sequence, enzymes = NULL, patterns = NULL,
    circular = NULL, database = NULL, methylation = "unknown") {

  caller <- "find_restriction_sites()"
  methylation <- ggchord_match_arg(methylation, c("unknown", "none", "dam_dcm"))
  normalized <- ggchord_normalize_sequence_input(
    sequence, "find_restriction_sites()"
  )
  ids <- normalized$ids
  seqs <- normalized$sequences
  seq_lens <- nchar(seqs)
  topology <- ggchord_search_topology(sequence, circular, ids, caller)
  if (!is.null(patterns) && !is.null(database)) ggchord_stop(caller, ": supply patterns or database")
  using_builtin <- is.null(patterns) && is.null(database)
  defs <- if (using_builtin) ggchord_prepared_builtin_rebase() else
    ggchord_normalize_restriction_patterns(if (!is.null(patterns)) patterns else database)
  if (!is.null(enzymes)) {
    if (!is.character(enzymes) || anyNA(enzymes)) ggchord_stop("find_restriction_sites(): enzymes must be character")
    unknown <- setdiff(enzymes, unique(defs$enzyme))
    if (length(unknown)) ggchord_stop("Unknown restriction enzyme(s): ", paste(unknown, collapse = ", "))
    keep_idx <- which(defs$enzyme %in% enzymes)
    ord_idx <- keep_idx[order(match(defs$enzyme[keep_idx], enzymes), keep_idx)]
    rcs_all <- attr(defs, "ggchord_rc", exact = TRUE)
    pal_all <- attr(defs, "ggchord_palindrome", exact = TRUE)
    defs <- defs[ord_idx, , drop = FALSE]
    if (!is.null(rcs_all)) {
      attr(defs, "ggchord_rc") <- rcs_all[ord_idx]
      attr(defs, "ggchord_palindrome") <- pal_all[ord_idx]
    }
  }
  empty_template <- function() {
    out <- data.frame(seq_id=character(),match_id=character(),pattern_id=character(),pattern_source_row=integer(),enzyme=character(),preferred_enzyme=character(),is_preferred_enzyme=logical(),motif=character(),source_motif=character(),motif_length=integer(),recognition_sequence=character(),start=integer(),end=integer(),crosses_origin=logical(),strand=character(),ncuts=integer(),blunt=logical(),end_type=character(),position=numeric(),display_position=numeric(),enzyme_site_count=integer(),anchor_kind=character(),organism=character(),supplier_codes=character(),suppliers=character(),commercial=logical(),database_version=character(),source=character(),blocked_by=character(),methylation_motif=character(),sensitivity_source=character(),methylation_status=character(),display_warning=character(),stringsAsFactors=FALSE)
    for (k in 1:4) {
      out[[paste0("cut_offset_", k)]] <- numeric()
      out[[paste0("cut_", k, "_unwrapped")]] <- numeric()
      out[[paste0("cut_", k)]] <- numeric()
    }
    out
  }

  n_defs <- nrow(defs)
  if (n_defs == 0L || length(seqs) == 0L) {
    out <- empty_template()
  } else {
    motifs <- defs$motif
    mlens <- nchar(motifs)
    rcs <- attr(defs, "ggchord_rc", exact = TRUE)
    if (is.null(rcs)) rcs <- vapply(motifs, ggchord_reverse_complement, character(1L), USE.NAMES = FALSE)
    is_pal <- attr(defs, "ggchord_palindrome", exact = TRUE)
    if (is.null(is_pal)) {
      nc_t <- defs$ncuts
      c1t <- as.numeric(defs$cut_offset_1); c2t <- as.numeric(defs$cut_offset_2)
      c3t <- as.numeric(defs$cut_offset_3); c4t <- as.numeric(defs$cut_offset_4)
      b1t <- ifelse(c1t > 0, c1t, c1t + 1); b2t <- ifelse(c2t > 0, c2t, c2t + 1)
      b3t <- ifelse(c3t > 0, c3t, c3t + 1); b4t <- ifelse(c4t > 0, c4t, c4t + 1)
      is_pal <- (rcs == motifs) & (
        nc_t == 0L |
        (nc_t == 2L & c1t != 0 & c2t != 0 & (b1t + b2t == mlens)) |
        (nc_t == 4L & ((b1t + b2t == mlens & b3t + b4t == mlens) |
                       (b1t + b4t == mlens & b2t + b3t == mlens)))
      )
    }

    # Precompute per-definition cut metadata once across all sequences
    ncuts_v <- defs$ncuts
    blunt_v <- defs$blunt
    co1 <- as.numeric(defs$cut_offset_1); co2 <- as.numeric(defs$cut_offset_2)
    co3 <- as.numeric(defs$cut_offset_3); co4 <- as.numeric(defs$cut_offset_4)
    bo1 <- ifelse(co1 > 0, co1, co1 + 1); bo2 <- ifelse(co2 > 0, co2, co2 + 1)
    bo3 <- ifelse(co3 > 0, co3, co3 + 1); bo4 <- ifelse(co4 > 0, co4, co4 + 1)
    k1 <- ncuts_v > 0L & co1 != 0; k2 <- ncuts_v > 0L & co2 != 0
    k3 <- ncuts_v > 0L & co3 != 0; k4 <- ncuts_v > 0L & co4 != 0
    end_type_v <- ifelse(ncuts_v == 0L, "unknown",
      ifelse(ncuts_v == 1L, "nick",
        ifelse(ncuts_v == 4L, "complex",
          ifelse(!k1 | !k2, "unknown",
            ifelse((blunt_v %in% TRUE) | (bo1 == bo2), "blunt",
              ifelse(bo1 < bo2, "5_prime_overhang", "3_prime_overhang"))))))
    anchor_kind_v <- ifelse(ncuts_v > 0L, "cut", "recognition")

    # Unique queries across all definitions (forward + non-palindromic reverse)
    plus_q <- motifs
    minus_q <- rcs[!is_pal]
    all_q <- unique(c(plus_q, minus_q))
    all_q_lens <- nchar(all_q)
    plus_q_idx <- match(plus_q, all_q)
    minus_q_idx <- match(rcs, all_q)

    # Accumulate compact hit indices (seq_idx, def_idx, strand_flag, start_pos)
    chunks_s <- list(); chunks_d <- list(); chunks_st <- list(); chunks_pos <- list()
    chunks_rec <- list(); n_chunks <- 0L

    for (s in seq_along(seqs)) {
      target <- seqs[s]
      circ <- topology[s]
      len <- seq_lens[s]
      valid_q <- which(all_q_lens <= len)
      if (!length(valid_q)) next
      max_m <- max(all_q_lens[valid_q])
      search <- if (circ && max_m > 1L) paste0(target, substr(target, 1L, min(len, max_m - 1L))) else target
      scan_res <- .Call(c_iupac_scan_all, search, all_q[valid_q], as.integer(len))
      hit_q_local <- scan_res[[1L]]
      hit_pos_all <- scan_res[[2L]]
      if (!length(hit_q_local)) next
      hit_q <- valid_q[hit_q_local]
      # Group hits by query index once (O(hits))
      hits_by_q <- split(hit_pos_all, hit_q)
      q_keys <- as.integer(names(hits_by_q))
      hits_lookup <- vector("list", length(all_q))
      hits_lookup[q_keys] <- hits_by_q

      # Extract recognition substring once per unique query instead of per isoschizomer
      rec_by_q <- vector("list", length(all_q))
      for (qk in q_keys) {
        mq <- all_q_lens[qk]
        st_q <- hits_lookup[[qk]]
        rec_by_q[[qk]] <- substring(search, st_q, st_q + mq - 1L)
      }

      # Preserve exact (d in 1..n_defs, strand in c("+", "-")) ordering!
      for (d in seq_len(n_defs)) {
        m <- mlens[d]
        if (m > len) next
        qp <- plus_q_idx[d]
        st_plus <- hits_lookup[[qp]]
        if (length(st_plus)) {
          n_chunks <- n_chunks + 1L
          chunks_s[[n_chunks]] <- rep.int(s, length(st_plus))
          chunks_d[[n_chunks]] <- rep.int(d, length(st_plus))
          chunks_st[[n_chunks]] <- rep.int(1L, length(st_plus))
          chunks_pos[[n_chunks]] <- st_plus
          chunks_rec[[n_chunks]] <- rec_by_q[[qp]]
        }
        if (!is_pal[d]) {
          qm <- minus_q_idx[d]
          st_minus <- hits_lookup[[qm]]
          if (length(st_minus)) {
            n_chunks <- n_chunks + 1L
            chunks_s[[n_chunks]] <- rep.int(s, length(st_minus))
            chunks_d[[n_chunks]] <- rep.int(d, length(st_minus))
            chunks_st[[n_chunks]] <- rep.int(2L, length(st_minus))
            chunks_pos[[n_chunks]] <- st_minus
            chunks_rec[[n_chunks]] <- rec_by_q[[qm]]
          }
        }
      }
    }

    if (n_chunks == 0L) {
      out <- empty_template()
    } else {
      hs <- unlist(chunks_s, use.names = FALSE)
      hd <- unlist(chunks_d, use.names = FALSE)
      hst <- unlist(chunks_st, use.names = FALSE)
      starts <- unlist(chunks_pos, use.names = FALSE)
      rec_seq <- unlist(chunks_rec, use.names = FALSE)
      n_hits <- length(starts)
      numbers <- seq_len(n_hits)
      strand_ch <- rep.int("+", n_hits)
      is_minus <- (hst == 2L)
      if (any(is_minus)) strand_ch[is_minus] <- "-"
      m_hit <- mlens[hd]
      len_hit <- seq_lens[hs]
      circ_hit <- topology[hs]

      # Vectorized boundary offsets & cuts using in-place indexed overwrite (no ifelse copies)
      b1 <- bo1[hd]; b2 <- bo2[hd]; b3 <- bo3[hd]; b4 <- bo4[hd]
      kn1 <- k1[hd]; kn2 <- k2[hd]; kn3 <- k3[hd]; kn4 <- k4[hd]
      if (any(is_minus)) {
        hm <- hd[is_minus]; mm <- m_hit[is_minus]
        b1[is_minus] <- mm - bo2[hm]; b2[is_minus] <- mm - bo1[hm]
        b3[is_minus] <- mm - bo4[hm]; b4[is_minus] <- mm - bo3[hm]
        kn1[is_minus] <- k2[hm]; kn2[is_minus] <- k1[hm]
        kn3[is_minus] <- k4[hm]; kn4[is_minus] <- k3[hm]
      }

      check_exact_range <- function(b_vec, kn_vec) {
        if (any(kn_vec)) {
          bv <- b_vec[kn_vec]; sv <- starts[kn_vec]
          if (any(abs(bv) > 2^52) || any(abs(sv) + abs(bv) >= 2^53))
            ggchord_stop("find_restriction_sites(): cut offsets exceed exact double-precision integer range (2^53 - 1)")
        }
      }
      check_exact_range(b1, kn1); check_exact_range(b2, kn2)
      check_exact_range(b3, kn3); check_exact_range(b4, kn4)

      calc_cut <- function(b_vec, kn_vec) {
        u <- rep(NA_real_, n_hits)
        if (any(kn_vec)) u[kn_vec] <- starts[kn_vec] + b_vec[kn_vec] - 1
        cv <- u
        if (any(kn_vec)) {
          cm <- kn_vec & circ_hit
          if (any(cm)) cv[cm] <- ((u[cm] - 1) %% len_hit[cm]) + 1
          lm <- kn_vec & !circ_hit & (cv < 0 | cv > len_hit)
          if (any(lm)) cv[lm] <- NA_real_
        }
        list(u = u, c = cv)
      }
      r1 <- calc_cut(b1, kn1); r2 <- calc_cut(b2, kn2)
      r3 <- calc_cut(b3, kn3); r4 <- calc_cut(b4, kn4)

      finish_unwrapped <- starts + m_hit - 1L
      finish <- finish_unwrapped
      if (any(circ_hit)) finish[circ_hit] <- ((finish_unwrapped[circ_hit] - 1L) %% len_hit[circ_hit]) + 1L
      pos_na <- rep(NA_real_, n_hits)

      out <- list2DF(list(
        seq_id = ids[hs],
        match_id = sprintf("%s:%s:%s:%d:%06d", ids[hs], defs$pattern_id[hd], strand_ch, starts, numbers),
        pattern_id = defs$pattern_id[hd],
        pattern_source_row = defs$pattern_source_row[hd],
        enzyme = defs$enzyme[hd],
        preferred_enzyme = defs$preferred_enzyme[hd],
        is_preferred_enzyme = defs$is_preferred_enzyme[hd],
        motif = motifs[hd],
        source_motif = defs$source_motif[hd],
        motif_length = m_hit,
        recognition_sequence = rec_seq,
        start = starts,
        end = as.integer(finish),
        crosses_origin = finish_unwrapped > len_hit,
        strand = strand_ch,
        ncuts = ncuts_v[hd],
        blunt = blunt_v[hd],
        end_type = end_type_v[hd],
        position = pos_na,
        display_position = pos_na,
        anchor_kind = anchor_kind_v[hd],
        organism = defs$organism[hd],
        supplier_codes = defs$supplier_codes[hd],
        suppliers = defs$suppliers[hd],
        commercial = defs$commercial[hd],
        database_version = defs$database_version[hd],
        source = defs$source[hd],
        blocked_by = defs$blocked_by[hd],
        methylation_motif = defs$methylation_motif[hd],
        sensitivity_source = defs$sensitivity_source[hd],
        methylation_status = defs$methylation_status[hd],
        display_warning = defs$display_warning[hd],
        cut_offset_1 = co1[hd], cut_1_unwrapped = r1$u, cut_1 = r1$c,
        cut_offset_2 = co2[hd], cut_2_unwrapped = r2$u, cut_2 = r2$c,
        cut_offset_3 = co3[hd], cut_3_unwrapped = r3$u, cut_3 = r3$c,
        cut_offset_4 = co4[hd], cut_4_unwrapped = r4$u, cut_4 = r4$c
      ))
    }
  }
  reference_profiles <- data.frame()
  common_db <- tryCatch(ggchord_builtin_common_features(),
    error = function(e) NULL)
  if (!is.null(common_db) && all(c("reference_sequences",
      "reference_enzyme_profiles") %in% names(common_db))) {
    profile_rows <- lapply(seq_along(seqs), function(i) {
      matched <- common_db$reference_sequences$reference_id[
        common_db$reference_sequences$sequence == seqs[i]]
      if (!length(matched)) return(NULL)
      profile_index <- match(matched[1L],
        common_db$reference_enzyme_profiles$reference_id)
      if (is.na(profile_index)) return(NULL)
      profile <- common_db$reference_enzyme_profiles[
        profile_index, , drop = FALSE]
      profile$seq_id <- ids[i]
      profile
    })
    profile_rows <- Filter(Negate(is.null), profile_rows)
    if (length(profile_rows)) reference_profiles <-
      ggchord_rbind_fill(profile_rows)
  }
  if (nrow(out) && methylation == "unknown") {
    out$methylation_status <- rep("unknown", nrow(out))
    formerly_blocked <- out$display_warning %in% "methylation_blocked"
    out$display_warning[formerly_blocked] <- NA_character_
  }
  if (nrow(out) && methylation != "unknown") {
    explicit_status <- !is.na(out$methylation_status) &
      nzchar(out$methylation_status)
    if (methylation == "none") {
      inferred <- ifelse(is.na(out$blocked_by),
        "unknown", "unblocked")
      out$methylation_status[!explicit_status] <- inferred[!explicit_status]
    } else {
      target_by_id <- setNames(seqs, ids)
      known <- tolower(out$blocked_by) %in% c("dam", "dcm") &
        !is.na(out$methylation_motif) & nzchar(trimws(out$methylation_motif))
      context_matches <- rep(FALSE, nrow(out))
      context_matches[known] <- vapply(which(known), function(i) {
        target <- target_by_id[[as.character(out$seq_id[i])]]
        len <- nchar(target)
        positions <- seq.int(out$start[i] - 6L,
          out$start[i] + out$motif_length[i] + 5L)
        is_circ <- isTRUE(topology[[as.character(out$seq_id[i])]])
        if (!is_circ) positions <- positions[positions >= 1L & positions <= len]
        else positions <- ((positions - 1L) %% len) + 1L
        # Recognition site span within the extracted flanking window.
        recog_offset <- if (!is_circ) min(6L, out$start[i] - 1L) else 6L
        recog_lo <- recog_offset + 1L
        recog_hi <- recog_offset + out$motif_length[i]
        window <- paste0(substring(target, positions, positions), collapse = "")
        motif <- toupper(out$methylation_motif[i])
        mlen <- nchar(motif)
        # Overlapping methylation motifs are independent candidates.
        rx <- paste0("(?=", ggchord_iupac_regex(motif), ")")
        hits <- gregexpr(rx, window, perl = TRUE)[[1L]]
        hits <- hits[hits > 0L]
        any((hits + mlen - 1L) >= recog_lo & hits <= recog_hi)
      }, logical(1L))
      out$methylation_status[!explicit_status] <- "unknown"
      out$methylation_status[known & !explicit_status] <- "unblocked"
      out$methylation_status[context_matches & !explicit_status] <- "blocked"
      inferred_warning <- context_matches & !explicit_status
      out$display_warning[inferred_warning] <- "methylation_blocked"
    }
  }
  out$site_id <- out$match_id
  out$label <- out$enzyme
  out$pos <- out$recognition_start <- out$start
  out$recognition_end <- out$end
  out$cut_top <- out$cut_1
  out$cut_bottom <- out$cut_2
  out$cut_out_of_bounds <- if (nrow(out)) {
    (is.na(out$cut_1) & !is.na(out$cut_1_unwrapped)) |
      (is.na(out$cut_2) & !is.na(out$cut_2_unwrapped))
  } else logical()
  # Emit a separate cut event row per cleavage pair for every declared 4-cut
  # enzyme so pair identities remain stable even when pair 2 falls out of bounds.
  four_cut <- which(out$ncuts == 4L)
  if (length(four_cut)) {
    n0 <- nrow(out)
    n4 <- length(four_cut)
    cols <- unclass(out)
    cut_pair <- c(rep.int(1L, n0), rep.int(2L, n4))
    cols$site_id[four_cut] <- paste0(cols$match_id[four_cut], ":pair1")
    idx_exp <- c(seq_len(n0), four_cut)
    ord <- order(cols$seq_id[idx_exp], cols$start[idx_exp],
                 cols$match_id[idx_exp], cut_pair, method = "radix")
    # Single-pass gather into final sorted order (avoids double copy & rbind/make.unique)
    final_idx <- idx_exp[ord]
    p2_pos <- which(ord > n0)
    cols <- lapply(cols, `[`, final_idx)
    cols$cut_pair <- cut_pair[ord]
    cols$cut_top[p2_pos] <- cols$cut_3[p2_pos]
    cols$cut_bottom[p2_pos] <- cols$cut_4[p2_pos]
    cols$site_id[p2_pos] <- paste0(cols$match_id[p2_pos], ":pair2")
    cols$cut_out_of_bounds[p2_pos] <-
      (is.na(cols$cut_3[p2_pos]) & !is.na(cols$cut_3_unwrapped[p2_pos])) |
      (is.na(cols$cut_4[p2_pos]) & !is.na(cols$cut_4_unwrapped[p2_pos]))
    out <- list2DF(cols)
  }
  # A pair with one locatable member uses that actual boundary. Count the
  # distinct representative positions once, after all events are present.
  pos <- out$cut_top
  miss_top <- is.na(pos)
  if (any(miss_top)) pos[miss_top] <- out$cut_bottom[miss_top]
  is_zero_cut <- out$ncuts == 0L
  if (any(is_zero_cut)) pos[is_zero_cut] <- out$start[is_zero_cut]
  out$position <- as.numeric(pos)
  out$display_position <- out$position
  if (nrow(out)) {
    seq_u <- unique(out$seq_id); enz_u <- unique(out$enzyme)
    seq_i <- match(out$seq_id, seq_u); enz_i <- match(out$enzyme, enz_u)
    n_enz <- length(enz_u)
    ek <- (seq_i - 1L) * n_enz + enz_i
    fin <- is.finite(out$position)
    if (any(fin)) {
      ek_f <- ek[fin]; pos_f <- out$position[fin]
      ord_f <- order(ek_f, pos_f, method = "radix")
      ek_s <- ek_f[ord_f]; pos_s <- pos_f[ord_f]
      uniq_f <- c(TRUE, (ek_s[-1L] != ek_s[-length(ek_s)]) | (pos_s[-1L] != pos_s[-length(pos_s)]))
      counts_ek <- tabulate(ek_s[uniq_f], nbins = length(seq_u) * n_enz)
      out$enzyme_site_count <- counts_ek[ek]
    } else {
      out$enzyme_site_count <- integer(nrow(out))
    }
  }
  out$cut_status <- ggchord_annotation_cut_status(out)
  out$segments <- I(ggchord_segment_search_matches(out$start, out$end, seq_lens[match(out$seq_id, ids)]))
  out <- ggchord_search_annotation_table(out, "cut")
  attr(out, "reference_enzyme_profiles") <- reference_profiles
  out <- ggchord_mark_table(out, "cut")
  ggchord_attach_data_report(out, "find_restriction_sites", inputs = ids,
    metadata = list(database_version = unique(defs$database_version),
      topology = topology, methylation = methylation, reference_profiles = reference_profiles))
}

ggchord_filter_restriction_profile<-function(sites,set=c("all","unique","unique_dual","six_plus","unique_6plus","commercial","reference"),enzymes=NULL,min_site_length=NULL,cuts=NULL,window=NULL,commercial_only=FALSE,parent_set=c("all","commercial_all","commercial_nonredundant")){
  if(!is.data.frame(sites))ggchord_stop("filter_restriction_sites(): sites must be a data frame")
  set<-ggchord_match_arg(set);parent_set<-ggchord_match_arg(parent_set);if(!nrow(sites))return(sites)
  ggchord_require_columns(sites,c("seq_id","enzyme","motif_length","position"),"filter_restriction_sites()")
  if (set == "reference") {
    profiles <- attr(sites, "reference_enzyme_profiles")
    if (!is.data.frame(profiles) || !nrow(profiles)) {
      ggchord_stop(
        "filter_restriction_sites(set = \"reference\"): no exact reference ",
        "enzyme profile is available"
      )
    }
    missing_profiles <- setdiff(unique(as.character(sites$seq_id)),
      as.character(profiles$seq_id))
    if (length(missing_profiles)) {
      ggchord_stop(
        "filter_restriction_sites(set = \"reference\"): no profile for ",
        paste(missing_profiles, collapse = ", ")
      )
    }
    filtered <- lapply(unique(as.character(sites$seq_id)), function(id) {
      part <- sites[as.character(sites$seq_id) == id, , drop = FALSE]
      profile <- profiles[match(id, profiles$seq_id), , drop = FALSE]
      if (profile$profile_type == "none") return(part[FALSE, , drop = FALSE])
      if (profile$profile_type == "custom") {
        return(ggchord_filter_restriction_profile(part, set = "all",
          enzymes = profile$enzymes[[1L]], min_site_length = min_site_length,
          cuts = cuts, window = window, commercial_only = commercial_only,
          parent_set = "all"))
      }
      preset <- c(
        "Unique Cutters" = "unique",
        "Unique & Dual Cutters" = "unique_dual",
        "6+ Cutters" = "six_plus",
        "Unique 6+ Cutters" = "unique_6plus"
      )[[profile$set_name]]
      if (is.null(preset)) {
        ggchord_stop("Unsupported reference enzyme set: ", profile$set_name)
      }
      ggchord_filter_restriction_profile(part, set = preset,
        min_site_length = min_site_length, cuts = cuts, window = window,
        commercial_only = commercial_only, parent_set = parent_set)
    })
    attrs<-attributes(sites);out<-ggchord_rbind_fill(filtered);rownames(out)<-NULL
    for(nm in setdiff(names(attrs),c("names","row.names","class")))
      attr(out,nm)<-attrs[[nm]]
    if(!is.null(attr(out,"ggchord_evidence",exact=TRUE)))
      attr(out,"ggchord_evidence")<-ggchord_evidence_rows(out,strict=FALSE)
    return(out)
  }
  key<-paste(sites$seq_id,sites$enzyme,sep="\r")
  site_count<-if("enzyme_site_count"%in%names(sites))
    as.integer(sites$enzyme_site_count) else as.integer(table(key)[key])
  keep<-rep(TRUE,nrow(sites))
  if(set=="unique")keep<-keep&site_count==1L
  if(set=="unique_dual")keep<-keep&site_count%in%c(1L,2L)
  if(set=="six_plus")keep<-keep&sites$motif_length>=6L
  if(set=="unique_6plus")keep<-keep&site_count==1L&sites$motif_length>=6L
  if(set=="commercial"){
    if(!"commercial"%in%names(sites))ggchord_stop("filter_restriction_sites(): sites is missing commercial")
    keep<-keep&!is.na(sites$commercial)&sites$commercial
  }
  if(!is.null(enzymes)){
    if(!is.character(enzymes)||anyNA(enzymes)||any(!nzchar(enzymes)))ggchord_stop("filter_restriction_sites(): enzymes must be non-empty character values")
    keep<-keep&sites$enzyme%in%enzymes
  }
  if(!is.null(min_site_length)){
    if(!is.numeric(min_site_length)||length(min_site_length)!=1L||!is.finite(min_site_length)||min_site_length<0)ggchord_stop("filter_restriction_sites(): min_site_length must be one non-negative number")
    keep<-keep&sites$motif_length>=min_site_length
  }
  if(!is.null(cuts)){
    if(!is.numeric(cuts)||anyNA(cuts)||any(!is.finite(cuts))||any(cuts<0)||any(cuts!=as.integer(cuts)))ggchord_stop("filter_restriction_sites(): cuts must contain non-negative integers")
    keep<-keep&site_count%in%as.integer(cuts)
  }
  if(!is.null(window)){
    if(!is.numeric(window)||length(window)!=2L||any(!is.finite(window)))ggchord_stop("filter_restriction_sites(): invalid window")
    keep<-keep&if(window[1L]<=window[2L])sites$position>=window[1L]&sites$position<=window[2L] else sites$position>=window[1L]|sites$position<=window[2L]
  }
  if(!is.logical(commercial_only)||length(commercial_only)!=1L||is.na(commercial_only))ggchord_stop("filter_restriction_sites(): commercial_only must be TRUE or FALSE")
  if(commercial_only){
    if(!"commercial"%in%names(sites))ggchord_stop("filter_restriction_sites(): sites is missing commercial")
    keep<-keep&!is.na(sites$commercial)&sites$commercial
  }
  if(parent_set!="all"){
    if(!"commercial"%in%names(sites))ggchord_stop("filter_restriction_sites(): sites is missing commercial")
    keep<-keep&!is.na(sites$commercial)&sites$commercial
  }
  if(parent_set=="commercial_nonredundant"){
    ggchord_require_columns(sites,c("preferred_enzyme","is_preferred_enzyme"),"filter_restriction_sites()")
    candidate<-which(keep)
    if(length(candidate)){
      pair_key <- if ("cut_pair" %in% names(sites)) as.character(sites$cut_pair[candidate]) else rep("1", length(candidate))
      strand_key <- if ("strand" %in% names(sites)) as.character(sites$strand[candidate]) else rep("+", length(candidate))
      group<-paste(sites$seq_id[candidate],sites$preferred_enzyme[candidate],
        sites$start[candidate],pair_key,strand_key,sep="\r")
      source_order<-if("pattern_source_row"%in%names(sites))
        sites$pattern_source_row[candidate] else candidate
      rank<-order(group,!sites$is_preferred_enzyme[candidate],source_order,
        sites$enzyme[candidate])
      chosen<-candidate[rank][!duplicated(group[rank])]
      keep[candidate]<-FALSE;keep[chosen]<-TRUE
    }
  }
  attrs<-attributes(sites);out<-sites[keep,,drop=FALSE];rownames(out)<-NULL
  for(nm in setdiff(names(attrs),c("names","row.names","class")))attr(out,nm)<-attrs[[nm]]
  if(!is.null(attr(out,"ggchord_evidence",exact=TRUE)))
    attr(out,"ggchord_evidence")<-ggchord_evidence_rows(out,strict=FALSE)
  out
}
