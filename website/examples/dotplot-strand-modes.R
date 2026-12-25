library(ggchord)
library(ggplot2)

rc <- function(s) {
  chars <- rev(strsplit(s, "", fixed = TRUE)[[1]])
  paste(chartr("ACGT", "TGCA", chars), collapse = "")
}

set.seed(12)
bases <- c("A", "C", "G", "T")
bg1 <- paste(sample(bases, 120, replace = TRUE), collapse = "")
bg2 <- paste(sample(bases, 120, replace = TRUE), collapse = "")
motif <- paste(sample(bases, 32, replace = TRUE), collapse = "")
q_seq <- paste0(substr(bg1, 1, 25), motif, substr(bg1, 58, 120))
s_seq <- paste0(substr(bg2, 1, 25), rc(motif), substr(bg2, 58, 120))
seqs <- data.frame(seq_id = c("Q", "S"), length = c(nchar(q_seq), nchar(s_seq)), sequence = c(q_seq, s_seq))

fwd <- find_kmer_matches(seqs[1, ], seqs[2, ], k = 7, strand = "forward")
both <- find_kmer_matches(seqs[1, ], seqs[2, ], k = 7, strand = "both")

p_fwd <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(data = fwd, colour = "#2B5C7A", size = 0.9, alpha = 0.8) +
  layout_dotplot(x_order = "Q", y_order = "S") +
  coord_dotplot() +
  labs(title = paste0('strand = "forward" (n = ', nrow(fwd), ")"))

p_both <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_point(aes(colour = direction), data = both, size = 1.0, alpha = 0.85) +
  scale_colour_manual(values = c("+" = "#2B5C7A", "-" = "#B54F39"), name = "Direction") +
  layout_dotplot(x_order = "Q", y_order = "S") +
  coord_dotplot() +
  labs(title = paste0('strand = "both" (n = ', nrow(both), ")"))

ggchord_fusion(list(fwd = p_fwd, both = p_both)) +
  layout_fusion_grid(ncol = 2, gap = 5)
