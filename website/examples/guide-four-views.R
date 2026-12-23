library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 40, seq_id2 = "B", start2 = 30, end2 = 50)

base <- ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow() +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit
  )

ggchord_fusion(list(
  chord = base + coord_chord() + labs(title = "Chord"),
  rows = base + coord_collinear() + labs(title = "Collinear"),
  spokes = base + coord_spokes(start_angle = 90, fit = "labels") + labs(title = "Radial synteny"),
  columns = base + coord_sankey() + labs(title = "Sankey")
)) +
  layout_fusion_grid(ncol = 2)
