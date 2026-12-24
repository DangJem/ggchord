library(ggchord)
library(dplyr)

# Inspect built-in sequencing primers, bind them on pUC19, and scan restriction sites
primers_hit <- find_primer_bindings(plasmid_example_pUC19, circular = TRUE)
sites_all <- find_restriction_sites(plasmid_example_pUC19, circular = TRUE)
unique_6bp <- filter_restriction_sites(sites_all, min_site_length = 6, cuts = 1)
common_feats <- find_common_features(plasmid_example_pUC19, circular = TRUE)
seq_stats <- sequence_statistics(plasmid_example_pUC19)

# Build and translate the AmpR coding sequence from pUC19
amp_raw <- flagship_circular_example$references$pUC19$features |>
  filter(label == "AmpR") |>
  transmute(
    feature_id = "pUC19_AmpR",
    seq_id = seq_id,
    start = start,
    end = end,
    strand = strand,
    phase = 0L
  )
amp_cds <- build_ggchord_cds(amp_raw, genetic_code = 11L)
translated <- translate_ggchord_cds(amp_cds, plasmid_example_pUC19)

# Compute column-wise residue frequencies and pairwise differences on a real protein alignment
prot_file <- system.file("extdata", "tutorial", "protein-aligned.fasta", package = "ggchord")
prot_aln <- read_aligned_fasta(prot_file, alphabet = "AA")
freqs <- alignment_frequencies(prot_aln)
diffs <- alignment_differences(prot_aln, reference = "gi|12644515|sp|Q9MBB1|CHSY_EQU")

list(
  primer_catalog_rows = nrow(primer_catalog()),
  pUC19_primers = primers_hit[, intersect(names(primers_hit), c("seq_id", "name", "start", "end", "strand"))],
  unique_6bp_cutters = nrow(unique_6bp),
  common_features_found = nrow(common_feats),
  pUC19_stats = seq_stats[, intersect(names(seq_stats), c("seq_id", "length", "gc_pct", "at_pct"))],
  ampR_protein_prefix = substr(translated$sequence[1], 1, 24),
  alignment_freq_rows = nrow(freqs),
  alignment_diff_rows = nrow(diffs)
)
