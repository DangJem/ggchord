library(ggchord)

# Wrap a 4-sequence DNA alignment with consensus and bits logo
aln <- as_ggchord_alignment(
  c(Seq1 = "ACGT-ACGTACGTA", Seq2 = "ACGT-ACTTACGTA",
    Seq3 = "ACGTTACGTAC-TA", Seq4 = "ACGT-ACGTAC-TA"),
  alphabet = "DNA", alignment_id = "demo"
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_consensus() +
  geom_logo(method = "bits") +
  layout_grid(columns_per_line = 7, block_gap = 5) +
  coord_grid(ratio = 1.05)
