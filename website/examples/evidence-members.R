library(ggchord)
library(dplyr)

file <- system.file(
  "extdata", "tutorial", "MT108731.1__MT118296.1.tsv", package = "ggchord"
)
hits <- read_blast(file, source_file = TRUE)
reference <- seq_data_example |>
  filter(accver %in% c("MT108731.1", "MT118296.1"))
audit <- validate_ggchord_data(hits, role = "link", sequences = reference)
stopifnot(audit$valid)

selected <- filter_ggchord_links(hits, min_pident = 90, sort_by = "-length")
unique_hits <- deduplicate_ggchord_links(selected, by = "exact")
merged <- merge_ggchord_links(unique_hits, max_gap = 500)
members <- data_report(merged, sections = "lineage")$lineage
merged |>
  select(qstart, qend, sstart, send, n_members, is_summary) |>
  mutate(source_members = members$source_members)
