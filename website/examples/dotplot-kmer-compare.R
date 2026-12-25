library(ggchord)
library(ggplot2)
library(dplyr)

fa <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
aln <- read_aligned_fasta(fa, alphabet = "DNA")
raw_dna <- gsub("-", "", unname(aln$strings[1:2]))
short_id <- sub(".*\\|([^|]+)\\|[^|]+$", "\\1", names(aln$strings)[1:2])
seqs <- data.frame(seq_id = short_id, length = nchar(raw_dna), sequence = raw_dna)

make_panel <- function(k_val) {
  hits <- find_kmer_matches(seqs[1, ], seqs[2, ], k = k_val, strand = "forward")
  ggchord(seqs, aes(seq_id = seq_id, length = length)) +
    geom_dotplot_point(data = hits, colour = "#2B5C7A", size = 0.55, alpha = 0.65) +
    layout_dotplot(x_order = seqs$seq_id[1], y_order = seqs$seq_id[2]) +
    coord_dotplot() +
    labs(title = paste0("k = ", k_val, " (n = ", nrow(hits), ")"))
}

ggchord_fusion(list(k5 = make_panel(5), k9 = make_panel(9), k15 = make_panel(15))) +
  layout_fusion_grid(ncol = 3, gap = 4)
