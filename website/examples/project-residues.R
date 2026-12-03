library(ggchord)
library(dplyr)

cds <- data.frame(accver = "A", start = 31, end = 48, strand = "-",
                  feature_id = "g1", phase = 0L)
residues <- data.frame(feature_id = "segment", parent_id = "g1", start = 2, end = 3)
model <- build_ggchord_cds(cds)
project_ggchord_features(residues, model) |>
  select(accver, start, end, strand)
