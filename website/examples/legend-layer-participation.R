library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  seq_id = c("A", "B"), start = c(25, 35), end = c(60, 65),
  strand = c("+", "-")
)

backbones <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq(aes(colour = seq_id)) +
  coord_collinear()

fixed <- backbones +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes, fill = "#354454")
# @step fixed plot fixed

forced <- backbones +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = genes, fill = "#354454", show.legend = TRUE)
# @step forced plot forced

shared <- backbones +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = seq_id), data = genes)
# @step shared plot shared

backbones +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand), data = genes, id = "genes") +
  scale_for(scale_fill_strand(), layers = "genes")
