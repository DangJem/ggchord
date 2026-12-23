library(ggchord)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
genes <- data.frame(
  seq_id = c("A", "B"), start = c(60, 12), end = c(75, 20), strand = c("+", "-"),
  feature_id = c("g1", "g2")
)
hits <- data.frame(
  seq_id = "A", start = c(20, 70), end = c(40, 75),
  seq_id2 = "B", start2 = c(30, 10), end2 = c(50, 15), identity_pct = c(95, 80)
)

relations <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, id = "matches"
  ) +
  scale_for(scale_fill_identity_pct(), layers = "matches") +
  coord_chord(fit = "labels")
# @step ribbons plot relations

relations +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        feature_id = feature_id, fill = strand),
    data = genes, id = "coding"
  ) +
  geom_gene_label(aes(feature_id = feature_id, label = feature_id), data = genes, layer = "coding") +
  scale_for(scale_fill_strand(), layers = "coding")
