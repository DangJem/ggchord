library(ggchord)
library(ggplot2)

rc <- function(s) {
  chars <- rev(strsplit(s, "", fixed = TRUE)[[1]])
  paste(chartr("ACGT", "TGCA", chars), collapse = "")
}

set.seed(21)
bases <- c("A", "C", "G", "T")
r_dir <- paste(sample(bases, 24, replace = TRUE), collapse = "")
r_inv <- paste(sample(bases, 22, replace = TRUE), collapse = "")
dna <- paste0(
  paste(sample(bases, 20, replace = TRUE), collapse = ""),
  r_dir, paste(sample(bases, 18, replace = TRUE), collapse = ""), r_dir,
  paste(sample(bases, 24, replace = TRUE), collapse = ""),
  r_inv, paste(sample(bases, 16, replace = TRUE), collapse = ""), rc(r_inv),
  paste(sample(bases, 20, replace = TRUE), collapse = "")
)

seq_df <- data.frame(seq_id = "PlasmidX", length = nchar(dna), sequence = dna)
hits <- find_kmer_matches(seq_df, seq_df, k = 7, strand = "both")

ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(aes(colour = direction), data = hits, size = 0.85, alpha = 0.8) +
  scale_colour_manual(values = c("+" = "#2B5C7A", "-" = "#B54F39"), name = "Direction") +
  coord_dotplot() +
  labs(title = "Self-dotplot: direct (+) and inverted (-) repeats")
