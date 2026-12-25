library(ggchord)
library(ggplot2)

fa <- system.file("extdata", "tutorial", "protein-aligned.fasta", package = "ggchord")
raw_aln <- read_aligned_fasta(fa, alphabet = "AA")
sub_seqs <- substr(raw_aln$strings[1:5], 316, 335)
names(sub_seqs) <- sub(".*\\|([^|]+)\\|[^|]*$", "\\1", names(raw_aln$strings)[1:5])

aln <- as_ggchord_alignment(sub_seqs, alphabet = "AA", alignment_id = "chs_sub")
stats <- transform(
  alignment_statistics(aln, margin = "column"),
  cons_pct = 100 * (1 - ifelse(is.na(entropy), 0, entropy) / log2(20))
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("AA", palette = "clustalx_static", guide = "none") +
  geom_consensus() +
  layout_track("cons", side = "top", thickness = 11, gap = 2) +
  geom_track_col(aes(pos = column, y = cons_pct), data = stats,
                 track = "cons", fill = "#2B5C7A", inherit.aes = FALSE) +
  scale_for(scale_y_continuous("Cons. (%)", limits = c(0, 100)), tracks = "cons") +
  geom_logo(method = "bits") +
  coord_grid(ratio = 1.0) +
  theme(plot.title = element_text(margin = margin(b = 12))) +
  labs(title = "protein-aligned.fasta (cols 316–335)")
