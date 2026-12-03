library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "emales-pair.paf", package = "ggchord")
hits <- read_paf(file)
hits |>
  filter(sstrand == "-") |>
  select(.source_line, target_start0, target_end0, sstart, send, sstrand) |>
  slice_head(n = 3)
