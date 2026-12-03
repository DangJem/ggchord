library(ggchord)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
annotation <- record$features
target <- annotation |>
  filter(type == "CDS", anno == "lacZα") |>
  pull(feature_id)
window <- find_ggchord_loci(
  record$seq_data, annotation, target, upstream = 10, downstream = 10
)
collection <- ggchord_data(record$seq_data, features = list(annotation = annotation))
detail <- focus_ggchord_data(collection, window)
detail$features$annotation |>
  filter(feature_id %in% target) |>
  select(source_accver, source_start, source_end, start, end, strand)
