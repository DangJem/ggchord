library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
cells <- read_aligned_fasta(file, alphabet = "DNA")
cells |>
  filter(accver == "gi|6273285|gb|AF191659.1|AF191", between(alignment_column, 341, 345)) |>
  select(alignment_column, symbol, is_gap, source_position, source_scope)
