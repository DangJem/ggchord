library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 80))
hits <- data.frame(
  seq_id = c("A", "A", "B"), start = c(10, 55, 20), end = c(35, 80, 45),
  seq_id2 = c("B", "C", "C"), start2 = c(50, 15, 50), end2 = c(75, 40, 75),
  identity_pct = c(96, 84, 62)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        fill = identity_pct),
    data = hits, alpha = 0.65
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  binned = base + scale_fill_identity_pct(binned = TRUE) + labs(title = "binned = TRUE (stepped)"),
  cont = base + scale_fill_identity_pct(binned = FALSE) + labs(title = "binned = FALSE (continuous)")
)) +
  layout_fusion_grid(ncol = 2)
