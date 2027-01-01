library(ggchord)
library(dplyr)

gff_path <- system.file("extdata/tutorial/MT108731.1.gff3", package = "ggchord")
blast_path <- system.file("extdata/tutorial/MT108731.1__MT118296.1.tsv", package = "ggchord")

seqs <- data.frame(
  seq_id = c("MT108731.1", "MT118296.1"),
  length = c(64323, 32090)
)
genes <- read_gff3(gff_path, feature_types = "CDS") |>
  filter((end - start + 1) >= 1200)
hits <- read_blast(blast_path) |>
  filter(identity_pct >= 80, (end - start + 1) >= 1000)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 24) +
  geom_link_ribbon(
    aes(fill = identity_pct), data = hits, id = "hits", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_gene(
    aes(fill = strand), data = genes, id = "genes", position = position_lanes_strand()
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 8)) +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_collinear(fit = "labels", clip = "off")
