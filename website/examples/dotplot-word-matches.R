library(ggchord)
library(ggplot2)
library(dplyr)

# The first two Opuntia records in the bundled Biopython alignment.
records <- sequence_detail_example$aligned_strings |>
  slice_head(n = 2) |>
  mutate(sequence = gsub("[-.]", "", sequence), length = nchar(sequence))

matches <- find_kmer_matches(
  query = slice(records, 1), subject = slice(records, 2),
  k = 5, strand = "forward"
) |>
  mutate(first_letter = substr(word, 1L, 1L))

ggchord(select(records, seq_id, length), aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = first_letter),
    data = matches, shape = 16, size = 0.72, alpha = 0.78
  ) +
  scale_colour_manual("First letter of the matching word", values = c(
    A = "#0A775B", C = "#226DA7", G = "#AE6816", T = "#A14460"),
    guide = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  layout_dotplot(x_order = records$seq_id[1], y_order = records$seq_id[2]) +
  coord_dotplot() +
  scale_x_continuous("Query AF191659.1 (bp)", breaks = c(1, 250, 500, 750, 894)) +
  scale_y_continuous("Subject AF191658.1 (bp)", breaks = c(1, 250, 500, 750, 896)) +
  theme_ggchord_publication() +
  theme(panel.background = element_rect(fill = "#FFFCF5", colour = NA),
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    legend.position = "bottom", legend.title.position = "top")
