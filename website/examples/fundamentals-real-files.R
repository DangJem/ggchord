library(ggplot2)
library(dplyr)
library(ggchord)

gff_file <- system.file("extdata", "tutorial", "MT108731.1.gff3", package = "ggchord")
blast_file <- system.file("extdata", "tutorial", "MT108731.1__MT118296.1.tsv", package = "ggchord")

seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% c("MT108731.1", "MT118296.1")) |>
  select(seq_id, length) |>
  as_ggchord_seq()
genes <- read_gff3(gff_file, feature_types = "CDS")
hits <- read_blast(blast_file, format = "outfmt6") |>
  filter_ggchord_links(min_identity_pct = 85, min_length = 800)

ggchord(seqs) +
  geom_link_ribbon(aes(fill = identity_pct), data = hits, alpha = 0.55) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq() +
  geom_gene(data = genes, fill = "#2B5C7A", colour = NA) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.08,
                 label_layout = label_fixed(offset = 0, offset_along = -3)) +
  coord_collinear(fit = "labels", clip = "off")
