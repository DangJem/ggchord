library(ggplot2)
library(ggchord)

ref <- data.frame(seq_id = "Duplex", length = 24, domain_type = "cell", topology = "linear")
bases <- as_ggchord_residues(c(Duplex = "ATGCCCGGGAATTCGATATCACGT"), alphabet = "DNA", pair = "complement")
primers <- data.frame(
  seq_id = c("Duplex", "Duplex"),
  start = c(2, 16),
  end = c(9, 23),
  strand = c("+", "-"),
  pair_member = c("first", "second"),
  name = c("Fwd", "Rev")
)

ggchord(ref, aes(seq_id = seq_id, length = length, topology = topology)) +
  layout_pair(gap = 4.2) +
  geom_seq(shape = "none") +
  geom_residue(data = bases, inherit.aes = FALSE) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_primer(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, pair_member = pair_member),
    data = primers, fill = "#2A6B8F", thickness = 2.0, inherit.aes = FALSE
  ) +
  annotation_seq_ends() +
  scale_seq_continuous(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
