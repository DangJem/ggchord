library(ggchord)
library(dplyr)

# Find exact 5-mer matches between two bundled Opuntia chloroplast sequences
records <- sequence_detail_example$aligned_strings |>
  slice_head(n = 2) |>
  mutate(sequence = gsub("[-.]", "", sequence), length = nchar(sequence))

matches <- find_kmer_matches(slice(records, 1), slice(records, 2), k = 5, strand = "forward") |>
  mutate(first_letter = substr(word, 1L, 1L))

ggchord(select(records, seq_id, length), aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = first_letter),
    data = matches, size = 0.75, alpha = 0.78
  ) +
  layout_dotplot(x_order = records$seq_id[1], y_order = records$seq_id[2]) +
  coord_dotplot()
