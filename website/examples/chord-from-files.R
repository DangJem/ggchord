library(ggchord)
library(dplyr)

gff_path <- system.file("extdata", "tutorial", "MT108731.1.gff3", package = "ggchord")
blast_path <- system.file("extdata", "tutorial", "MT108731.1__MT118296.1.tsv", package = "ggchord")

genes <- read_gff3(gff_path, feature_types = "CDS") |>
  filter((end - start + 1) >= 1200)
hits <- read_blast(blast_path) |>
  filter_ggchord_links(min_length = 1000, min_identity_pct = 85)
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% c("MT108731.1", "MT118296.1")) |>
  select(seq_id, length)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(fill = identity_pct), data = hits, id = "hits", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_gene(
    aes(fill = strand), data = genes, id = "genes", position = position_lanes_strand()
  ) +
  scale_for(scale_fill_identity_pct(), layers = "hits") +
  scale_for(scale_fill_strand(), layers = "genes") +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(orientation = "tangent", offset = 7)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels", clip = "off")
