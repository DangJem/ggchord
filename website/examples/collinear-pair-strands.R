library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "Oligo", length = 18, seq_unit = "bp", topology = "linear")
bases <- as_ggchord_residues(
  c(Oligo = "ATGCCGGAATTCGTACGA"),
  alphabet = "DNA",
  pair = "complement"
)
cuts <- data.frame(seq_id = "Oligo", b1 = 7, b2 = 11, enzyme = "EcoRI")

ggchord(ref, aes(seq_id = seq_id, length = length, topology = topology)) +
  layout_pair(gap = 3.2) +
  geom_seq(shape = "none") +
  geom_residue(
    aes(
      seq_id = seq_id, pos = pos, letter = letter,
      alphabet = alphabet, pair_member = pair_member
    ),
    data = bases, inherit.aes = FALSE
  ) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_cuts(
    aes(seq_id = seq_id, boundary = b1, boundary2 = b2),
    data = cuts, colour = "#B54F39", linewidth = 0.9, inherit.aes = FALSE
  ) +
  annotation_seq_ends() +
  scale_seq_continuous(guide = "none") +
  coord_collinear(fit = "labels", clip = "off") +
  theme_ggchord_minimal()
