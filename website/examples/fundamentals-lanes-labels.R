library(ggplot2)
library(ggchord)

seqs <- data.frame(seq_id = "Operon", length = 1000)
genes <- data.frame(
  seq_id = "Operon",
  feature_id = paste0("g", 1:5),
  start = c(80, 210, 260, 520, 620),
  end = c(290, 440, 480, 740, 880),
  strand = c("+", "+", "-", "+", "-"),
  label = c("dnaA", "dnaN", "recF", "gyrB", "gyrA")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "genes", position = position_lanes_strand()
  ) +
  scale_fill_strand(name = "Strand") +
  geom_gene_label(
    aes(label = label), layer = "genes",
    label_layout = label_repel(offset = 4)
  ) +
  coord_collinear(fit = "labels")
