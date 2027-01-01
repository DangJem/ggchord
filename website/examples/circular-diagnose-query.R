library(ggchord)

seq_df <- data.frame(seq_id = "pDiag", length = 1000) |> as_ggchord_seq(topology = "circular")
genes <- data.frame(
  seq_id = "pDiag", feature_id = c("ori", "ampR", "lacZ"),
  start = c(80, 360, 720), end = c(260, 620, 920), strand = c("+", "-", "+")
)

p <- ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, feature_id = feature_id),
    data = genes, id = "genes", fill = "#2A837C", position = position_offset(-2.8)
  ) +
  geom_feature_label(
    aes(feature_id = feature_id, label = feature_id),
    data = genes, layer = "genes",
    label_layout = label_layout_repel(region = "outside", offset = 5)
  ) +
  coord_circular(radius = 0.82, fit = "labels", clip = "off") +
  theme_ggchord_plasmid()

m <- measure_ggchord_layout(p, width = 160, height = 160, units = "mm", device = "pdf")
diag <- diagnose_ggchord(m)
cat("issues =", nrow(diag$issues), "\n")

mapped <- map_ggchord_position(
  m,
  data.frame(source_seq_id = "pDiag", source_position = c(1, 250, 500, 750)),
  from = "source", to = "display"
)
print(mapped[, c("source_seq_id", "source_position", "x", "y", "status")])
