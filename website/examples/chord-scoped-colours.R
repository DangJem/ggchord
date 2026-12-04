library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  accver = c("A", "B"), start = c(60, 12), end = c(75, 20), strand = c("+", "-"),
  feature_id = c("g1", "g2")
)
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70), qend = c(40, 75),
  saccver = "B", sstart = c(30, 10), send = c(50, 15), pident = c(95, 80)
)

relations <- ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(aes(fill = pident), data = hits, id = "matches") +
  scale_for(scale_fill_pident(), layers = "matches") +
  coord_chord(fit = "labels")
# @step ribbons plot relations

relations +
  geom_gene(aes(fill = strand), data = genes, id = "coding") +
  geom_gene_label(aes(label = feature_id), data = genes, anchor_layer = "coding") +
  scale_for(scale_fill_strand(), layers = "coding")
