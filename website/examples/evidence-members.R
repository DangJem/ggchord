library(ggchord)
library(dplyr)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  qaccver = "A", qstart = c(10, 10, 17, 60, 80), qend = c(15, 15, 20, 65, 82),
  saccver = "B", sstart = c(20, 20, 27, 50, 70), send = c(25, 25, 30, 55, 72),
  qstrand = "+", sstrand = "+", pident = c(95, 95, 96, 99, 75)
)
report <- validate_ggchord_data(hits, role = "link", sequences = reference)
stopifnot(report$valid)

# @step observations data hits[c("qstart", "qend", "pident")]
# @section kept
selected <- filter_ggchord_links(hits, min_pident = 90)
unique_hits <- deduplicate_ggchord_links(selected, by = "exact")
# @step kept data c(above_threshold = nrow(selected), distinct = nrow(unique_hits))
merged <- merge_ggchord_links(unique_hits, max_gap = 2)
merged |>
  select(qstart, qend, sstart, send, n_members, is_summary, source_members)
