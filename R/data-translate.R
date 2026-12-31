#' Translate source-backed CDS with exact codon provenance
#'
#' Uses the complete observed codons in [build_ggchord_cds()], including codons
#' split across segments. Extraction follows biological segment order; negative
#' DNA/RNA strands are complemented. Biostrings supplies genetic codes and
#' translation, and is required only when this function is called.
#'
#' A known genetic_code is required for every model. No sequence, phase,
#' missing end or translation exception is inferred. Stops remain `*`, including
#' internal stops; they are not replaced or removed. The result is an observed
#' translation, not a validation of gene function or a predicted full protein.
#' Partial-end trimming follows the supplied CDS map and is reported in models.
#'
#' @param cds A map from [build_ggchord_cds()].
#' @param sequences Named character vector of complete forward source strings,
#'   or a data frame with unique seq_id and sequence (e.g. [read_fasta_lengths()]
#'   with keep_sequence = TRUE). DNAStringSet/RNAStringSet are also accepted.
#'   Every CDS source must exist and contain its declared intervals.
#' @param alphabet Explicit `"DNA"` (default) or `"RNA"`; ungapped IUPAC only.
#' @param initiation `"literal"` (default) translates every codon literally.
#'   `"start"` uses the genetic code's alternative initiation codons for the
#'   first codon only; it requires a complete biological 5-prime end.
#' @param ambiguous `"error"` (default) rejects ambiguous codons; `"solve"`
#'   uses Biostrings to resolve them, emitting X when not uniquely resolvable.
#' @return A list with models (coding_sequence, protein_sequence and policies),
#'   nucleotides (one row per observed coding base) and residues (one row per
#'   codon, with source_positions, source_cds_rows and source_cds_segments list
#'   columns in transcription order). Residues use the CDS feature_id as their
#'   observed-protein seq_id, not an inferred external accession. Nucleotides
#'   retain genomic seq_id/pos and codon_index/codon_base;
#'   both tables can be displayed with [geom_grid()]. Source input and the
#'   original CDS map remain in provenance. No alignment is computed.
#'   Both tables declare `source_scope = "source"` for their coordinate
#'   frames: the genomic source for nucleotides and the observed protein
#'   identified by its CDS feature ID for residues.
#' @seealso <https://bioconductor.org/packages/Biostrings>
#' @export
#' @examples
#' coding <- data.frame(feature_id="cds1", seq_id="A", start=1, end=9, strand="+", phase=0)
#' cds <- build_ggchord_cds(coding, genetic_code=11)
#' translated <- translate_ggchord_cds(cds, c(A="ATGAAATAA"), alphabet="DNA")
#' translated$models
#' translated$residues
translate_ggchord_cds <- function(cds, sequences, alphabet = "DNA",
    initiation = "literal", ambiguous = "error") {

  caller <- "translate_ggchord_cds()"
  cds <- ggchord_project_model(cds, caller)
  alphabet <- ggchord_match_arg(alphabet, c("DNA", "RNA"))
  initiation <- ggchord_match_arg(initiation, c("literal", "start"))
  ambiguous <- ggchord_match_arg(ambiguous, c("error", "solve"))
  if (!requireNamespace("Biostrings", quietly = TRUE))
    ggchord_stop(caller, ": install the optional Biostrings package for translation")
  original <- sequences
  if (inherits(sequences, c("DNAStringSet", "RNAStringSet"))) sequences <- as.character(sequences)
  if (is.data.frame(sequences)) {
    if ("alphabet" %in% names(sequences) && any(as.character(sequences$alphabet) == "AA", na.rm = TRUE))
      ggchord_stop(caller, ": source strings require nucleotide alphabet (DNA or RNA)")
    ggchord_require_columns(sequences, c("seq_id", "sequence"), caller)
    ids <- as.character(sequences$seq_id); strings <- sequences$sequence
  } else { ids <- names(sequences); strings <- sequences }
  if (!is.character(strings) || !length(strings) || anyNA(strings) || is.null(ids) ||
      length(ids) != length(strings) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    ggchord_stop(caller, ": supply forward source strings with unique nonempty accession IDs")
  allowed <- if (alphabet == "DNA") "^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$" else "^[ACGURYSWKMBDHVNacguryswkmbdhvn]+$"
  if (any(!grepl(allowed, strings))) ggchord_stop(caller, ": source strings must be ungapped IUPAC ", alphabet)
  models <- cds$models
  if (anyNA(models$genetic_code)) ggchord_stop(caller, ": every CDS needs an explicit genetic_code")
  if (initiation == "start" && any(models$partial5))
    ggchord_stop(caller, ": initiation = 'start' requires a complete 5-prime end; use 'literal' for partial CDS")
  n_mod <- nrow(models)
  coding <- protein <- character(n_mod)
  source_rows <- split(seq_len(nrow(cds$expanded_data)), cds$expanded_data$feature_id)
  source_index <- match(models$feature_id, names(source_rows))
  segment_index <- match(models$feature_id, names(cds$segments))
  sequence_index <- match(models$seq_id, ids)
  sequence_lengths <- nchar(strings)

  pos_list <- vector("list", n_mod)
  sym_list <- vector("list", n_mod)
  sr_list  <- vector("list", n_mod)
  ss_list  <- vector("list", n_mod)
  counts   <- integer(n_mod)

  for (i in seq_len(n_mod)) {
    at <- sequence_index[i]
    fid <- models$feature_id[i]
    sid <- models$seq_id[i]
    strd <- models$strand[i]
    if (is.na(at)) ggchord_stop(caller, ": missing source sequence for '", sid, "'")
    rows <- source_rows[[source_index[i]]]
    if (max(cds$expanded_data$end[rows]) > sequence_lengths[at]) {
      ggchord_stop(caller, ": CDS exceeds source string for '", fid, "'")
    }
    s <- cds$segments[[segment_index[i]]]
    ns <- nrow(s)
    if (ns == 1L) {
      positions <- if (strd == "+") seq.int(s$start[1L], s$end[1L]) else seq.int(s$end[1L], s$start[1L])
      raw_str <- substr(strings[at], s$start[1L], s$end[1L])
      symbols <- strsplit(raw_str, "", fixed = TRUE)[[1L]]
      if (strd == "-") symbols <- rev(ggchord_alignment_complement(symbols, alphabet))
    } else {
      positions <- unlist(lapply(seq_len(ns), function(j)
        if (strd == "+") seq.int(s$start[j], s$end[j]) else seq.int(s$end[j], s$start[j])), use.names = FALSE)
      symbols <- substring(strings[at], positions, positions)
      if (strd == "-") symbols <- ggchord_alignment_complement(symbols, alphabet)
    }
    coding[i] <- paste0(symbols, collapse = "")
    counts[i] <- length(positions)
    pos_list[[i]] <- positions
    sym_list[[i]] <- symbols
    sr_list[[i]]  <- rep(s$source_row, s$cds_end - s$cds_start + 1L)
    ss_list[[i]]  <- rep(s$source_segment_index, s$cds_end - s$cds_start + 1L)
  }

  # Batch translate once per unique genetic code using DNAStringSet/RNAStringSet
  code_groups <- split(seq_len(n_mod), as.character(models$genetic_code))
  for (key in names(code_groups)) {
    idx <- code_groups[[key]]
    code <- tryCatch(Biostrings::getGeneticCode(key),
      error = function(e) ggchord_stop(caller, ": unsupported genetic_code ", key))
    input_set <- if (alphabet == "DNA") Biostrings::DNAStringSet(coding[idx]) else Biostrings::RNAStringSet(coding[idx])
    translated_set <- tryCatch(
      as.character(Biostrings::translate(input_set, genetic.code = code,
        no.init.codon = initiation == "literal", if.fuzzy.codon = ambiguous)),
      error = function(e) {
        # Identify exact failing CDS for identical error diagnostic
        for (j in idx) {
          inp1 <- if (alphabet == "DNA") Biostrings::DNAString(coding[j]) else Biostrings::RNAString(coding[j])
          tryCatch(as.character(Biostrings::translate(inp1, genetic.code = code,
            no.init.codon = initiation == "literal", if.fuzzy.codon = ambiguous)),
            error = function(e2) ggchord_stop(caller, ": translation failed for CDS '", models$feature_id[j],
              "' (ambiguous = '", ambiguous, "'): ", conditionMessage(e2)))
        }
      }
    )
    protein[idx] <- unname(translated_set)
  }

  # Flat columnar assembly for nucleotides & residues (avoids 2GB rbind of data.frames with list-columns)
  total_nt <- sum(counts)
  codon_counts <- counts %/% 3L
  total_aa <- sum(codon_counts)

  nt_df <- list2DF(list(
    row_id = rep(models$feature_id, counts),
    column = sequence(counts),
    letter = unlist(sym_list, use.names = FALSE),
    pos = unlist(pos_list, use.names = FALSE),
    seq_id = rep(models$seq_id, counts),
    is_gap = rep(FALSE, total_nt),
    strand = rep(models$strand, counts),
    alphabet = rep(alphabet, total_nt),
    domain_type = rep("cell", total_nt),
    source_verified = rep(TRUE, total_nt),
    source_scope = rep("source", total_nt),
    codon_index = rep(sequence(codon_counts), each = 3L),
    codon_base = rep(1:3, total_aa),
    source_cds_row = unlist(sr_list, use.names = FALSE),
    source_cds_segment = unlist(ss_list, use.names = FALSE)
  ))

  res_split <- strsplit(protein, "", fixed = TRUE)
  all_res <- unlist(res_split, use.names = FALSE)
  all_pos <- nt_df$pos
  all_sr  <- nt_df$source_cds_row
  all_ss  <- nt_df$source_cds_segment
  all_codons <- unlist(lapply(seq_len(n_mod), function(i) {
    cnt <- counts[i]
    substring(coding[i], seq.int(1L, cnt, 3L), seq.int(3L, cnt, 3L))
  }), use.names = FALSE)

  # Split triplets once cleanly via matrix columns -> list of 3-element vectors
  if (total_aa > 0L) {
    pos_m <- matrix(all_pos, nrow = 3L)
    sr_m  <- matrix(all_sr, nrow = 3L)
    ss_m  <- matrix(all_ss, nrow = 3L)
    aa_src_pos <- lapply(seq_len(total_aa), function(k) pos_m[, k])
    aa_src_sr  <- lapply(seq_len(total_aa), function(k) sr_m[, k])
    aa_src_ss  <- lapply(seq_len(total_aa), function(k) ss_m[, k])
  } else {
    aa_src_pos <- aa_src_sr <- aa_src_ss <- list()
  }

  aa_df <- list2DF(list(
    row_id = rep(models$feature_id, codon_counts),
    column = sequence(codon_counts),
    letter = all_res,
    pos = sequence(codon_counts),
    seq_id = rep(models$feature_id, codon_counts),
    is_gap = rep(FALSE, total_aa),
    strand = rep("+", total_aa),
    alphabet = rep("AA", total_aa),
    domain_type = rep("cell", total_aa),
    source_verified = rep(TRUE, total_aa),
    source_scope = rep("source", total_aa),
    genetic_code = rep(models$genetic_code, codon_counts),
    codon = all_codons,
    is_stop = (all_res == "*"),
    source_positions = I(aa_src_pos),
    source_cds_rows = I(aa_src_sr),
    source_cds_segments = I(aa_src_ss),
    genomic_accver = rep(models$seq_id, codon_counts),
    genomic_strand = rep(models$strand, codon_counts)
  ))

  models$coding_sequence <- coding; models$protein_sequence <- protein
  models$initiation <- initiation; models$ambiguous <- ambiguous
  models$translation_status <- ifelse(models$partial5 | models$partial3, "observed_partial", "observed_complete")
  result <- list(models = models, nucleotides = nt_df, residues = aa_df,
    report = list(operation = "translate_ggchord_cds", cds = cds, source_sequences = original, alphabet = alphabet,
      engine = "Biostrings", engine_version = as.character(utils::packageVersion("Biostrings")),
      initiation = initiation, ambiguous = ambiguous, coordinate_system = "1-based-inclusive"))
  result$nucleotides <- ggchord_mark_table(result$nucleotides, "residue")
  result$residues <- ggchord_mark_table(result$residues, "residue")
  result
}
