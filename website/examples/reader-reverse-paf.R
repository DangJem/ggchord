library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "emales-pair.paf", package = "ggchord")
hits <- read_paf(file)
hits |>
  filter(strand2 == "-") |>
  select(.source_line, target_start0, target_end0, start2, end2, strand2) |>
  slice_head(n = 1)
