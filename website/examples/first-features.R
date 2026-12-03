library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)
genes <- data.frame(
  accver = c("A", "B"), start = c(60, 12), end = c(75, 20), strand = c("+", "-")
)

ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  geom_gene(data = genes) +
  coord_chord()
