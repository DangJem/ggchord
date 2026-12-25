library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
hits <- data.frame(seq_id = "A", start = 20, end = 48, seq_id2 = "B", start2 = 24, end2 = 52)

p <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 42, fit = "labels", clip = "off")

m <- measure_ggchord_layout(p, width = 160, height = 130, units = "mm", device = "pdf")
diag <- diagnose_ggchord(m)
cat("issues =", nrow(diag$issues), "\n")

mapped <- map_ggchord_position(
  m,
  data.frame(source_seq_id = c("A", "B"), source_position = c(30, 40)),
  from = "source", to = "display"
)
print(mapped[, c("source_seq_id", "source_position", "x", "y", "status")])
