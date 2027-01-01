library(ggchord)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

p <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, id = "links"
  ) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  coord_chord(fit = "labels")

snap <- measure_ggchord_layout(p, width = 160, height = 110, units = "mm", device = "pdf")
diag <- diagnose_ggchord(snap)
mapped <- map_ggchord_position(
  snap,
  data.frame(source_seq_id = c("A", "B"), source_position = c(30, 40)),
  from = "source", to = "display"
)
list(issues = nrow(diag$issues), mapped = mapped[, c("source_seq_id", "source_position", "x", "y", "status")])
