library(ggplot2)
library(ggchord)

ref <- data.frame(seq_id = "Hybrid", length = 12, domain_type = "cell", topology = "linear")
bases <- as_ggchord_residues(
  c(Hybrid = "ATGCCGAATTCG"),
  alphabet = "DNA",
  pair = c(Hybrid = "TACGGATTAAGC"),
  pair_order = "aligned"
)
mm <- data.frame(seq_id = "Hybrid", pos = 6, pair_member = "first")

ggchord(ref, aes(seq_id = seq_id, length = length, topology = topology)) +
  layout_pair(gap = 3.2) +
  geom_seq(shape = "none") +
  geom_residue(data = bases, inherit.aes = FALSE) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_site(
    aes(seq_id = seq_id, pos = pos, pair_member = pair_member),
    data = mm, shape = "diamond", size = 3.0, side = "positive", gap = 1.5,
    colour = "#B54F39", inherit.aes = FALSE
  ) +
  annotation_seq_ends() +
  scale_seq_continuous(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
