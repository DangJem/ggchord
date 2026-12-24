library(ggchord)

# Convert custom-named data frames into canonical ggchord tables
raw_seqs <- data.frame(
  contig = c("chrA", "chrB"),
  bp = c(1000, 850),
  stringsAsFactors = FALSE
)
seq_tbl <- as_ggchord_seq(raw_seqs, columns = c(seq_id = "contig", length = "bp"))

raw_feats <- data.frame(
  contig = c("chrA", "chrA", "chrB"),
  from = c(100, 410, 200),
  to = c(320, 520, 460),
  dir = c("+", "-", "+"),
  gene_name = c("dnaA", "gyrB", "recA"),
  stringsAsFactors = FALSE
)
feat_tbl <- as_ggchord_feature(
  raw_feats,
  columns = c(seq_id = "contig", start = "from", end = "to", strand = "dir", label = "gene_name")
)

raw_links <- data.frame(
  q = "chrA", qs = 100, qe = 320,
  s = "chrB", ss = 200, se = 460,
  pid = 91.5,
  stringsAsFactors = FALSE
)
link_tbl <- as_ggchord_link(
  raw_links,
  columns = c(
    seq_id = "q", start = "qs", end = "qe",
    seq_id2 = "s", start2 = "ss", end2 = "se",
    identity_pct = "pid"
  )
)

# Convert unaligned character strings into a one-based Grid table
grid_cells <- as_ggchord_grid(
  c(seq1 = "ATGGACT", seq2 = "ATGACCT"),
  alphabet = "DNA"
)

# Bundle tables, run clean_ggchord_data(), validate genome hierarchy, and summarize with data_report()
bundle <- ggchord_data(
  sequences = seq_tbl,
  features = feat_tbl,
  links = link_tbl
)
cleaned <- clean_ggchord_data(bundle, empty_label = "replace", replacement_label = "unnamed")
hier_check <- validate_ggchord_hierarchy(
  sequences = data.frame(seq_id = c("chrA", "chrB"), length = c(1000, 850), genome_id = c("G1", "G1")),
  genomes = data.frame(genome_id = "G1")
)

list(
  feature_preview = cleaned$features$features[, c("seq_id", "start", "end", "strand", "label")],
  grid_cells = nrow(grid_cells),
  hierarchy_valid = is.list(hier_check) || is.data.frame(hier_check),
  report_sections = names(data_report(cleaned))
)
