# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Build a real window-by-window k-mer similarity matrix on pUC19 + synthetic tandem array
# pUC19 sequence is read verbatim from inst/extdata/tutorial/pUC19.fna (R2 real sequence + repeat probe)
fa_path <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
fa_lines <- readLines(fa_path)
puc19_dna <- paste(fa_lines[!startsWith(fa_lines, ">")], collapse = "")

# Extract a 400-bp core repeat unit from pUC19 (1..400 bp) and assemble a 4-copy tandem + inverted array
unit_fwd <- substr(puc19_dna, 1, 400)
revcomp <- function(s) {
  chars <- rev(strsplit(s, "", fixed = TRUE)[[1]])
  comp <- c(A = "T", T = "A", C = "G", G = "C")
  paste(unname(comp[chars]), collapse = "")
}
mutate_seq <- function(s, rate, seed) {
  set.seed(seed)
  ch <- strsplit(s, "", fixed = TRUE)[[1]]
  idx <- which(runif(length(ch)) < rate)
  bases <- c("A", "C", "G", "T")
  for (j in idx) ch[j] <- sample(setdiff(bases, ch[j]), 1L)
  paste(ch, collapse = "")
}

# Construct a 2,400-bp locus: flank + 3 direct tandem copies (0%, 4%, 10% divergence) + 1 inverted copy + flank
locus_seq <- paste0(
  substr(puc19_dna, 501, 900),
  unit_fwd,
  mutate_seq(unit_fwd, 0.04, 101),
  mutate_seq(unit_fwd, 0.10, 202),
  revcomp(mutate_seq(unit_fwd, 0.05, 303)),
  substr(puc19_dna, 1001, 1400)
)
locus_len <- nchar(locus_seq)

# Compute exact 100-bp non-overlapping window 7-mer Jaccard similarity (canonical strand-agnostic k-mers)
win_size <- 100L
starts <- seq(1L, locus_len, by = win_size)
ends <- pmin(starts + win_size - 1L, locus_len)
k <- 7L

window_kmers <- lapply(seq_along(starts), function(i) {
  s <- substr(locus_seq, starts[i], ends[i])
  n <- nchar(s)
  fwd <- substring(s, seq_len(n - k + 1L), seq_len(n - k + 1L) + k - 1L)
  rc_s <- revcomp(s)
  rev_k <- substring(rc_s, seq_len(n - k + 1L), seq_len(n - k + 1L) + k - 1L)
  unique(pmin(fwd, rev(rev_k)))
})

grid_idx <- expand.grid(i = seq_along(starts), j = seq_along(starts))
grid_idx$jaccard_pct <- mapply(function(i, j) {
  a <- window_kmers[[i]]; b <- window_kmers[[j]]
  100 * length(intersect(a, b)) / length(union(a, b))
}, grid_idx$i, grid_idx$j)

wins <- grid_idx |>
  transmute(
    seq_id = "Repeat_locus",
    start = starts[i],
    end = ends[i],
    seq_id2 = "Repeat_locus",
    start2 = starts[j],
    end2 = ends[j],
    similarity_pct = jaccard_pct
  )

seqs <- data.frame(seq_id = "Repeat_locus", length = locus_len, domain_type = "cell")
# @step inputs data head(wins[wins$start != wins$start2 & wins$similarity_pct > 25, ], 6)

# @section plot
ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_rect(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      fill = similarity_pct
    ),
    data = wins, colour = "#FFFFFF", linewidth = 0.12
  ) +
  scale_fill_gradientn(
    name = "7-mer similarity (%)",
    colours = c("#F8FAFC", "#DBEAFE", "#60A5FA", "#2563EB", "#D97706", "#B91C1C"),
    values = c(0, 0.08, 0.25, 0.50, 0.78, 1.0),
    limits = c(0, 100)
  ) +
  layout_dotplot(x_order = "Repeat_locus", y_order = "Repeat_locus") +
  coord_dotplot(ratio = 1) +
  labs(
    title = "Tandem and inverted repeat window similarity matrix (ModDotPlot / StainedGlass style)",
    subtitle = "100-bp non-overlapping windows · canonical 7-mer Jaccard similarity projected via geom_dotplot_rect()"
  ) +
  theme_ggchord_publication()
