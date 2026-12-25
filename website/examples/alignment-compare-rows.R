library(ggchord)

reads <- c(A = "AC-GT-AC", B = "AT-GT-AC", C = "AG-CT-AA")
alignment <- as_ggchord_alignment(reads, alphabet = "DNA")
window <- alignment[c("A", "B", "C"), 2:8]

scores <- alignment_statistics(window)

ggchord(alignment_cells(window)) +
  geom_seq() +
  geom_grid(reference = "A") +
  geom_consensus() +
  geom_track(aes(pos = column, y = majority_fraction), data = scores, geom = "col", inherit.aes = FALSE) +
  layout_track(thickness = 8) +
  layout_grid(columns_per_line = 4) +
  coord_grid()
