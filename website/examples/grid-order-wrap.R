library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(A = "ACGTACGTACGTACGT", B = "ACGAACGTACGTACGT", C = "ACGTAC-TACGTACCT"),
  alphabet = "DNA", alignment_id = "wrap"
)

p_rep <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  layout_grid(order = c("C", "A", "B"), columns_per_line = 8, block_gap = 4, repeat_labels = TRUE) +
  coord_grid(ratio = 1.0) +
  labs(title = "order = C,A,B | repeat_labels = TRUE")

p_norep <- ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  layout_grid(order = c("C", "A", "B"), columns_per_line = 8, block_gap = 4, repeat_labels = FALSE) +
  coord_grid(ratio = 1.0) +
  labs(title = "repeat_labels = FALSE")

ggchord_fusion(list(rep = p_rep, norep = p_norep), layout = layout_fusion_grid(ncol = 2, gap = 5))
