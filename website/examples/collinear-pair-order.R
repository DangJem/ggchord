library(ggplot2)
library(ggchord)

ref <- data.frame(seq_id = "Oligo", length = 14, domain_type = "cell", topology = "linear")
bases <- as_ggchord_residues(c(Oligo = "ATGCGAATTCGTAC"), alphabet = "DNA", pair = "complement")

base <- ggchord(ref, aes(seq_id = seq_id, length = length, topology = topology)) +
  geom_seq(shape = "none") +
  geom_residue(data = bases, inherit.aes = FALSE) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  annotation_seq_ends() +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  std = base +
    layout_pair(gap = 3.0, order = c("first", "second")) +
    coord_collinear(fit = "labels") +
    labs(title = 'order = c("first", "second")'),
  swap = base +
    layout_pair(gap = 3.0, order = c("second", "first")) +
    coord_collinear(fit = "labels") +
    labs(title = 'order = c("second", "first")')
)) +
  layout_fusion_grid(ncol = 1)
