library(ggplot2)
library(ggchord)

# Draw antiparallel DNA duplex strands with a staggered EcoRI cut
ref <- data.frame(seq_id = "Oligo", length = 18, domain_type = "cell", topology = "linear")
bases <- as_ggchord_residues(c(Oligo = "ATGCCGGAATTCGTACGA"), alphabet = "DNA", pair = "complement")
cuts <- data.frame(seq_id = "Oligo", b1 = 7, b2 = 11)

ggchord(ref, aes(seq_id = seq_id, length = length, topology = topology)) +
  layout_pair(gap = 3.2) +
  geom_seq(shape = "none") +
  geom_residue(data = bases, inherit.aes = FALSE) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_cuts(aes(seq_id = seq_id, boundary = b1, boundary2 = b2), data = cuts, colour = "#B54F39", inherit.aes = FALSE) +
  annotation_seq_ends() +
  scale_seq_continuous(guide = "none") +
  coord_collinear(fit = "labels")
