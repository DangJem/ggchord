library(ggchord)

cells <- as_ggchord_grid(
  c(Motif_1 = "TATAATGCGCTA", Motif_2 = "TATAATGCCA", Motif_3 = "TATAATGCGCTAAA"),
  alphabet = "DNA"
)

ggchord(cells) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  coord_grid(ratio = 1)
