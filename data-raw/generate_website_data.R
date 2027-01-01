# Rebuild the complete genome comparison and sequence-detail teaching data.
# Run Rscript data-raw/generate_website_data.R from the package root.
# Source records and coordinates are unchanged. Selection rules below reproduce
# the existing website flagships, including row order and biological strands.
pkgload::load_all(".", quiet = TRUE)
library(dplyr)
# Unchanged repository inputs; the full tables and display subsets are saved separately.
show_sequences <- read_fasta_lengths("examples/fasta/*.fna", alphabet = "DNA") |>
  select(seq_id, length, domain_type)
show_annotations <- read_gff3("examples/gff3/*.gff3", unstranded = "keep")
show_genes <- show_annotations |>
  filter(type == "CDS") |>
  select(seq_id, start, end, strand, anno)
show_alignments <- read_blast("examples/blastn-standard/*.tsv")
# At most three substantial observed HSPs per pair; no coordinates are invented.
show_links <- show_alignments |>
  filter(alignment_length >= 900, identity_pct >= 75) |>
  group_by(seq_id, seq_id2) |>
  slice_max(alignment_length, n = 3, with_ties = FALSE) |>
  ungroup()
# Select up to four source CDS per sequence, spread across annotation order.
# No feature is moved or invented; keep complete source tables separately.
show_features <- show_genes |>
  filter(end - start + 1 >= 500) |>
  group_by(seq_id) |>
  arrange(start, .by_group = TRUE) |>
  mutate(display_bin = ntile(row_number(), 4), informative = !is.na(anno) & anno != "hypothetical protein") |>
  group_by(seq_id, display_bin) |>
  arrange(desc(informative), desc(end - start), .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  select(seq_id, start, end, strand, anno)
# Also retain well-separated negative-strand CDS, if not already represented.
show_reverse <- show_genes |>
  filter(strand == "-", end - start + 1 >= 500) |>
  group_by(seq_id) |>
  arrange(start, .by_group = TRUE) |>
  dplyr::slice(c(1, n())) |>
  ungroup()
show_features <- bind_rows(show_features, show_reverse) |>
  distinct(seq_id, start, end, strand, .keep_all = TRUE) |>
  arrange(seq_id, start)
show_labels <- show_features
# Sample each observed strand separately across the source coordinates.
# Keep short CDS and retain the original strand and coordinates.
# Prefer a CDS overlapping a displayed ribbon endpoint within each positive-strand bin.
chord_link_ends <- bind_rows(
  transmute(show_links, seq_id = seq_id, lo = pmin(start, end), hi = pmax(start, end)),
  transmute(show_links, seq_id = seq_id2, lo = pmin(start2, end2), hi = pmax(start2, end2))
)
chord_endpoint_genes <- show_genes |>
  filter(strand == "+") |>
  semi_join(chord_link_ends, by = join_by(seq_id, overlaps(start, end, lo, hi)))
chord_genes <- show_genes |>
  filter(strand %in% c("+", "-")) |>
  left_join(mutate(chord_endpoint_genes, at_endpoint = TRUE),
    by = c("seq_id", "start", "end", "strand", "anno")) |>
  group_by(seq_id, strand) |>
  arrange(start, .by_group = TRUE) |>
  mutate(display_bin = ntile(row_number(), if (first(strand) == "+") 4L else 3L)) |>
  group_by(seq_id, strand, display_bin) |>
  arrange(desc(coalesce(at_endpoint, FALSE)), is.na(anno) | anno == "hypothetical protein",
    start, .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup() |>
  select(seq_id, start, end, strand, anno)
# Omit two short, crowded candidates from this linear display only.
# Both source rows remain in show_features and in the chord display.
show_linear_features <- show_features |>
  filter(!anno %in% c("tail assembly protein", "gp4 protein"))
# Separate adjacent and cross-row links, retaining original endpoint values.
show_pair_rows <- show_links |>
  mutate(
    query_row = match(seq_id, show_sequences$seq_id),
    subject_row = match(seq_id2, show_sequences$seq_id),
    span = abs(query_row - subject_row)
  )
show_adjacent <- show_pair_rows |> filter(span == 1)
# One longest observed HSP per non-neighbour pair keeps the long routes legible.
show_cross <- show_pair_rows |>
  filter(span > 1) |>
  group_by(seq_id, seq_id2) |>
  slice_max(alignment_length, n = 1, with_ties = FALSE) |>
  ungroup()

genome_comparison_example <- list(
  sequences = read_fasta_lengths("examples/fasta/*.fna", alphabet = "DNA", keep_sequence = TRUE),
  seq_data = show_sequences,
  annotations = show_annotations,
  alignments = show_alignments,
  source_alignments = read_blast("examples/blastn-standard/*.tsv", keep_source_file = TRUE) |>
    mutate(source_hsp_id = paste0("source-HSP-", row_number())),
  genes = show_genes, links = show_links, features = show_features,
  chord_features = chord_genes, linear_features = show_linear_features,
  adjacent_links = show_adjacent, cross_links = show_cross
)
aligned_dna <- read_aligned_fasta("examples/alignment/opuntia-aligned.fasta", "DNA", keep_source_file = TRUE)
aligned_strings <- data.frame(seq_id = rownames(aligned_dna), length = ncol(aligned_dna),
  sequence = unname(as.character(aligned_dna)))
sequence_detail_example <- list(
  plasmid_source = read_fasta_lengths("examples/plasmid/pUC19.fna", alphabet = "DNA",
    keep_sequence = TRUE, keep_source_file = TRUE),
  paf = read_paf("examples/format-inputs/emales-pair.paf"),
  dna_alignment = aligned_dna,
  protein_alignment = read_aligned_fasta("examples/alignment/protein-aligned.fasta", "AA"),
  aligned_strings = aligned_strings,
  protein_hits = read_blast("examples/format-inputs/emales-mavirus-blastp.tsv", keep_source_file = TRUE),
  source_coding_features = read_gff3("examples/format-inputs/emales-BVI_023A.gff3", unstranded = "keep", keep_source_file = TRUE),
  coding_genome = read_fasta_lengths("examples/format-inputs/emales-BVI_023A.fna",
    alphabet = "DNA", keep_sequence = TRUE),
  coding_features = read_gff3("examples/format-inputs/emales-BVI_023A.gff3", unstranded = "keep"),
  coding_proteins = read_fasta_lengths("examples/format-inputs/protein-pair.faa",
    alphabet = "AA", keep_sequence = TRUE)
)
# Import provenance retains source file names and coordinate conventions.
# A separate manifest fingerprints the unchanged source files for rebuilding.
inputs <- c("examples/format-inputs/emales-mavirus-blastp.tsv", "examples/plasmid/pUC19.fna", Sys.glob("examples/fasta/*.fna"), Sys.glob("examples/gff3/*.gff3"),
  Sys.glob("examples/blastn-standard/*.tsv"),
  "examples/format-inputs/emales-pair.paf", "examples/alignment/opuntia-aligned.fasta",
  "examples/alignment/protein-aligned.fasta", "examples/format-inputs/emales-BVI_023A.fna",
  "examples/format-inputs/emales-BVI_023A.gff3", "examples/format-inputs/protein-pair.faa")
write.table(data.frame(file = inputs, md5 = unname(tools::md5sum(inputs))),
  "data-raw/website-data-sources.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
sanitize_shipped_import <- function(x) {
  imp <- attr(x, "ggchord_import", exact = TRUE)
  if (is.list(imp) && !is.null(imp$annotation_files) && !is.null(imp$files)) {
    imp$annotation_files <- imp$files
    attr(x, "ggchord_import") <- imp
  }
  if (is.list(x) && !is.data.frame(x)) {
    attrs <- attributes(x)
    x <- lapply(x, sanitize_shipped_import)
    attributes(x) <- attrs
  }
  x
}
genome_comparison_example <- sanitize_shipped_import(genome_comparison_example)
sequence_detail_example <- sanitize_shipped_import(sequence_detail_example)
save(genome_comparison_example, file = "data/genome_comparison_example.rda", compress = "xz")
save(sequence_detail_example, file = "data/sequence_detail_example.rda", compress = "xz")
