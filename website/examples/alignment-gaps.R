library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
alignment <- read_aligned_fasta(file, alphabet = "DNA")
window <- alignment["gi|6273285|gb|AF191659.1|AF191", 341:345]
alignment_cells(window) |>
  select(column, letter, is_gap, pos, source_scope)
