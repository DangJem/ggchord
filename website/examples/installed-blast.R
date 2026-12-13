library(ggchord)
library(dplyr)

path <- system.file("extdata", "tutorial", "MT108731.1__MT118296.1.tsv",
                    package = "ggchord")
hits <- read_blast(path)
hits |>
  select(seq_id, seq_id2, start, end, start2, end2, identity_pct) |>
  slice_head(n = 1)
