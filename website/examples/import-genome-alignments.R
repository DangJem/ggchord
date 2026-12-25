library(ggchord)

# Read UCSC chain, MAF multiple alignment, and MUMmer delta alignment bundles
chain_file <- system.file("extdata", "tutorial", "dna_rna.chain", package = "ggchord")
maf_file <- system.file("extdata", "tutorial", "ucsc_mm9_chr10.maf", package = "ggchord")
delta_file <- system.file("extdata", "tutorial", "promer.delta", package = "ggchord")

chain_import <- read_chain(chain_file, python = Sys.getenv("GGCHORD_PYTHON", "python3"))
maf_import <- read_maf(maf_file, python = Sys.getenv("GGCHORD_PYTHON", "python3"))
delta_import <- read_delta(delta_file, executable = Sys.getenv("GGCHORD_SHOW_COORDS", "show-coords"))

chain_df <- chain_import$links[[1]]
delta_df <- delta_import$links[[1]]

list(
  chain_links = nrow(chain_df),
  chain_preview = head(chain_df[, intersect(names(chain_df), c("seq_id", "start", "end", "seq_id2", "start2", "end2", "strand2"))], 3),
  maf_alignments = length(maf_import$alignments),
  delta_links = nrow(delta_df),
  delta_preview = head(delta_df[, intersect(names(delta_df), c("seq_id", "start", "end", "seq_id2", "start2", "end2", "identity_pct"))], 3)
)
