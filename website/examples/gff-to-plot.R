library(ggchord)

file <- system.file("extdata", "tutorial", "MT108731.1.gff3", package = "ggchord")
genes <- read_gff3(file, feature_types = "CDS")
reference <- data.frame(seq_id = "MT108731.1", length = 64323)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes) +
  coord_collinear()
