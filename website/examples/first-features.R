library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)
genes <- data.frame(
  seq_id = c("A", "B"), start = c(60, 12), end = c(75, 20), strand = c("+", "-")
)

ggchord(reference) +
  geom_seq_arrow() +
  geom_link_ribbon(data = hit) +
  geom_seq_label() +
  geom_gene(data = genes) +
  coord_chord()
