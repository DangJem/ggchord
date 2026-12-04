library(ggchord)
library(dplyr)

reference <- data.frame(accver = "A", length = 100)
gene <- data.frame(accver = "A", start = 31, end = 48, strand = "-", feature_id = "g1")
window <- find_ggchord_loci(reference, gene, "g1", upstream = 5, downstream = 5)
# @step flanks data window[c("accver", "start", "end")]
collection <- ggchord_data(reference, features = list(genes = gene))
detail <- focus_ggchord_data(collection, window)
detail$features$genes |>
  select(feature_id, source_start, source_end, start, end, strand)
