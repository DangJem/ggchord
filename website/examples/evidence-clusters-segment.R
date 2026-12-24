library(ggchord)
library(dplyr)

# Filter, deduplicate, and merge pairwise links on bundled four-genome data
raw_links <- genome_comparison_example$links
filtered <- filter_ggchord_links(raw_links, min_identity = 78, min_length = 400)
deduped <- deduplicate_ggchord_links(filtered)
merged <- merge_ggchord_links(deduped, max_gap = 600)

# Link features by shared orthology cluster membership
demo_feats <- data.frame(
  seq_id = c("S1", "S1", "S2", "S2", "S3"),
  feature_id = c("g1", "g2", "g3", "g4", "g5"),
  start = c(100, 500, 120, 540, 150),
  end = c(320, 720, 340, 760, 370),
  strand = c("+", "-", "+", "-", "+"),
  stringsAsFactors = FALSE
)
membership <- data.frame(
  feature_id = c("g1", "g3", "g5", "g2", "g4"),
  cluster_id = c("OG01", "OG01", "OG01", "OG02", "OG02"),
  stringsAsFactors = FALSE
)
pair_tbl <- data.frame(
  seq_id = c("S1", "S2"),
  seq_id2 = c("S2", "S3"),
  stringsAsFactors = FALSE
)
cluster_links <- link_ggchord_clusters(demo_feats, membership = membership, pairs = pair_tbl)

# Segment a ggchord bundle and focus a quantitative track onto selected loci
loci <- data.frame(
  locus_id = c("L1", "L2"),
  seq_id = c("MT108731.1", "MT118296.1"),
  start = c(10000, 10000),
  end = c(20000, 20000),
  stringsAsFactors = FALSE
)
bundle <- ggchord_data(
  sequences = genome_comparison_example$sequences[, c("seq_id", "length")],
  features = genome_comparison_example$genes,
  links = raw_links
)
segmented <- segment_ggchord_data(bundle, loci = loci)
sig_df <- data.frame(
  seq_id = rep("MT108731.1", 6),
  pos = seq(5000, 30000, by = 5000),
  score = c(48, 52, 58, 55, 49, 46)
)
focused_track <- focus_ggchord_track(sig_df, sequences = bundle$sequences, loci = loci)

list(
  link_counts = c(raw = nrow(raw_links), filtered = nrow(filtered), deduped = nrow(deduped), merged = nrow(merged)),
  cluster_links = cluster_links[, c("seq_id", "start", "end", "seq_id2", "start2", "end2")],
  segmented_features = nrow(segmented$features),
  focused_track_rows = nrow(focused_track)
)
