library(ggchord)

file <- system.file("extdata", "tutorial", "MT108731.1.gff3", package = "ggchord")
genes <- read_gff3(file, feature_types = "CDS")
reference <- data.frame(accver = "MT108731.1", length = 64323)

ggchord(reference) +
  geom_seq_arrow() +
  geom_gene(data = genes) +
  coord_collinear()
