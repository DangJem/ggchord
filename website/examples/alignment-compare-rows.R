library(ggchord)

reads <- c(A = "AC-GT-AC", B = "AT-GT-AC", C = "AG-CT-AA")
alignment <- as_ggchord_alignment(reads, alphabet = "DNA")
window <- alignment[c("A", "B", "C"), 2:8]

ggchord(window) +
  geom_alignment(reference = "A") +
  geom_alignment_consensus() +
  geom_alignment_conservation() +
  coord_alignment(line_width = 4)
