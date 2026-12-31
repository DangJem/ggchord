library(ggchord)
library(ggplot2)
library(dplyr)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE)
hits <- find_kmer_matches(seq_df, seq_df, k = 9, strand = "both")

bin_w <- 150L
binned <- hits |>
  count(seq_id, seq_id2, qbin = (pos - 1) %/% bin_w, sbin = (pos2 - 1) %/% bin_w, name = "n") |>
  mutate(x = qbin * bin_w + bin_w / 2, y = sbin * bin_w + bin_w / 2)

p_raw <- ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(data = hits, colour = "#2B5C7A", size = 0.45, alpha = 0.35) +
  coord_dotplot() +
  labs(title = paste0("Raw 9-mers (n = ", nrow(hits), ")"))

p_bin <- ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_tile(aes(x = x, y = y, fill = n), data = binned, width = bin_w, height = bin_w, inherit.aes = FALSE) +
  scale_fill_signal(name = "Hits/bin") +
  coord_dotplot() +
  labs(title = "150 bp 2D binned counts")

ggchord_fusion(list(raw = p_raw, bin = p_bin)) +
  layout_fusion_grid(ncol = 2, gap = 5)
