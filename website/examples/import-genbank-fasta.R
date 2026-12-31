library(ggchord)

# Read FASTA sequence lengths, GenBank annotations, and protein signature matches
fasta_file <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
gb_file <- system.file("extdata", "tutorial", "pUC19c-L09137.2.gb", package = "ggchord")
sig_file <- system.file("extdata", "P00517-signatures.tsv", package = "ggchord")

fasta_lengths <- read_fasta_lengths(fasta_file, alphabet = "DNA")
gb_import <- read_genbank(gb_file, python = Sys.getenv("GGCHORD_PYTHON", "python3"))
sig_import <- read_signature_matches(sig_file)

gb_feats <- gb_import$features[[1]]
sig_feats <- sig_import$features[[1]]

list(
  fasta_lengths = fasta_lengths[, c("seq_id", "length", "domain_type")],
  genbank_sequences = gb_import$sequences[, c("seq_id", "length")],
  genbank_features = head(gb_feats[, intersect(names(gb_feats), c("seq_id", "start", "end", "strand", "type", "label"))], 5),
  protein_signatures = head(sig_feats[, intersect(names(sig_feats), c("seq_id", "start", "end", "signature", "database", "label"))], 5)
)
