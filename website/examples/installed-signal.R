library(ggchord)
library(dplyr)

path <- system.file("extdata", "pUC19-gc-100.bedGraph", package = "ggchord")
windows <- read_bedgraph(path)
windows |>
  select(seq_id, chromStart, chromEnd, start, end, value) |>
  slice_head(n = 1)
