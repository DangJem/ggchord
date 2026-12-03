library(ggchord)
library(dplyr)

file <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
cells <- read_aligned_fasta(file, alphabet = "DNA")
first_row <- cells |>
  filter(accver == first(accver))
gap <- min(first_row$alignment_column[first_row$is_gap])
first_row |>
  filter(between(alignment_column, gap - 2, gap + 2)) |>
  select(alignment_column, symbol, is_gap, source_position, source_scope)
