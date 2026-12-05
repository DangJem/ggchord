library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  accver = c("A", "B"), start = c(25, 35), end = c(60, 65),
  strand = c("+", "-")
)

backbones <- ggchord(reference) +
  geom_seq(aes(colour = accver)) +
  coord_collinear()

fixed <- backbones +
  geom_gene(data = genes, fill = "#354454")
# @step fixed plot fixed

forced <- backbones +
  geom_gene(data = genes, fill = "#354454", show.legend = TRUE)
# @step forced plot forced

shared <- backbones +
  geom_gene(aes(fill = accver), data = genes)
# @step shared plot shared

backbones +
  geom_gene(aes(fill = strand), data = genes, id = "genes") +
  scale_for(scale_fill_strand(), layers = "genes")
