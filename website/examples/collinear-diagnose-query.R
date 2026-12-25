library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = 20, end = 45,
  seq_id2 = "B", start2 = 25, end2 = 50
)

p <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")

m <- measure_ggchord_layout(p, width = 160, height = 100, units = "mm", device = "pdf")
diag <- diagnose_ggchord(m)
cat("issues =", nrow(diag$issues), "\n")

mapped <- map_ggchord_position(
  m,
  data.frame(source_seq_id = c("A", "B"), source_position = c(30, 40)),
  from = "source", to = "display"
)
print(mapped[, c("source_seq_id", "source_position", "x", "y", "status")])
