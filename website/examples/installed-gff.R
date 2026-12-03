library(ggchord)
library(dplyr)

path <- system.file("extdata", "tutorial", "MT108731.1.gff3", package = "ggchord")
features <- read_gff3(path, unstranded = "keep")
features |>
  filter(type == "CDS") |>
  select(accver, feature_id, start, end, strand, phase, .source_line) |>
  slice_head(n = 1)
