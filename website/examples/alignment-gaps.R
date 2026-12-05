library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
cells <- read_aligned_fasta(file, alphabet = "DNA")
cells |>
  filter(accver == "gi|6273285|gb|AF191659.1|AF191", between(col, 341, 345)) |>
  select(col, letter, is_gap, pos, source_scope)
