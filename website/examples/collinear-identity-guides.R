library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 100))
hits <- data.frame(
  seq_id = c("A", "A", "A"), start = c(8, 38, 68), end = c(26, 56, 86),
  seq_id2 = c("B", "B", "B"), start2 = c(8, 38, 68), end2 = c(26, 56, 86),
  identity_pct = c(68, 86, 97)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, alpha = 0.72
  ) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  layout_sequences(gap = 16) +
  coord_collinear(fit = "labels", clip = "off")

ggchord_fusion(list(
  binned = base + scale_fill_identity_pct(name = "Identity (%)", binned = TRUE) + labs(title = "binned = TRUE"),
  smooth = base + scale_fill_identity_pct(name = "Identity (%)", binned = FALSE) + labs(title = "binned = FALSE")
)) +
  layout_fusion_grid(ncol = 2)
