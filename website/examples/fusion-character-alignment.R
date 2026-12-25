library(ggchord)
library(ggplot2)

seqs <- c(
  RefA = "ATGGCC--ATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG",
  RefB = "ATGGCCG-ATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG",
  RefC = "ATGGCCATATTGTAAT--GCCGCTGAAAGGGTGCCCGATAG"
)
# Declare source coordinates so Fusion treats RefA-RefC as source-backed rows
src_meta <- data.frame(
  row_id = names(seqs),
  seq_id = names(seqs),
  start = 1,
  strand = "+",
  source_length = nchar(gsub("-", "", seqs))
)
aln <- as_ggchord_alignment(
  seqs,
  alphabet = "DNA",
  source_data = src_meta,
  alignment_id = "gap_zoom"
)
cells <- alignment_cells(aln)

p_aln <- ggchord(
  cells,
  aes(seq_id = seq_id, pos = column, letter = letter, source_pos = pos)
) +
  geom_grid(alphabet = "DNA", aligned = TRUE) +
  coord_grid() +
  labs(title = "Full gapped alignment (RefA / RefB / RefC)")

# Select source bases 4-11 on RefA; Fusion retains the internal gap columns
window <- data.frame(seq_id = "RefA", start = 4, end = 11)

fusion_magnify_auto(
  p_aln,
  window,
  level = "residue",
  expand = 1,
  layout = layout_fusion_grid(ncol = 1, heights = c(1, 1.2), gap = 6),
  detail = function(p) {
    p + labs(caption = "RefA 3-12 bp (alignment gaps preserved)") +
      theme(plot.caption = element_text(size = 9.5, hjust = 0.5, colour = "#334146", margin = margin(t = 6)))
  }
)
