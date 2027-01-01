library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
hits <- data.frame(
  seq_id = "A", start = c(20, 60), end = c(42, 82),
  seq_id2 = c("B", "C"), start2 = c(25, 20), end2 = c(47, 42)
)

p <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")

m <- measure_ggchord_layout(p, width = 160, height = 130, units = "mm", device = "pdf")
diag <- diagnose_ggchord(m)
cat("issues =", nrow(diag$issues), "\n")

mapped <- map_ggchord_position(
  m,
  data.frame(source_seq_id = c("A", "B"), source_position = c(30, 40)),
  from = "source", to = "display"
)
print(mapped[, c("source_seq_id", "source_position", "x", "y", "status")])
