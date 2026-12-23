library(ggchord)
library(dplyr)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = c(10, 10, 17, 60, 80), end = c(15, 15, 20, 65, 82),
  seq_id2 = "B", start2 = c(20, 20, 27, 50, 70), end2 = c(25, 25, 30, 55, 72),
  strand = "+", strand2 = "+", identity_pct = c(95, 95, 96, 99, 75)
)
report <- validate_ggchord_data(hits, role = "interval_link", sequences = reference)
stopifnot(report$valid)

# @step observations data hits[c("start", "end", "identity_pct")]
# @section kept
selected <- filter_ggchord_links(hits, min_identity_pct = 90)
unique_hits <- deduplicate_ggchord_links(selected, by = "exact")
# @step kept data c(above_threshold = nrow(selected), distinct = nrow(unique_hits))
merged <- merge_ggchord_links(unique_hits, max_gap = 2)
merged |>
  select(start, end, start2, end2, n_members, is_summary, source_members)
