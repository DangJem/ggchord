library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 90))
hits <- data.frame(
  seq_id = "A", start = c(20, 60), end = c(45, 82),
  seq_id2 = "B", start2 = c(22, 55), end2 = c(47, 77)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 10)

ggchord_fusion(list(
  neg = base + coord_sankey(column_gap = 38, curvature = -0.22, fit = "labels", clip = "off") + labs(title = "curvature = -0.22"),
  flat = base + coord_sankey(column_gap = 38, curvature = 0, fit = "labels", clip = "off") + labs(title = "curvature = 0"),
  pos = base + coord_sankey(column_gap = 38, curvature = 0.22, fit = "labels", clip = "off") + labs(title = "curvature = 0.22")
)) +
  layout_fusion_grid(ncol = 3)
