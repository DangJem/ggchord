library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(
  seq_id = "A", start = 20, end = 48,
  seq_id2 = "B", start2 = 25, end2 = 52,
  identity_pct = 92
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, alpha = 0.6
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.2) +
  scale_fill_identity_pct(guide = "none") +
  layout_sequences(gap = 14) +
  coord_collinear(fit = "labels", clip = "off")

ggchord_fusion(list(
  min = base + theme_ggchord_minimal() + labs(title = "minimal"),
  pub = base + theme_ggchord_publication() + labs(title = "publication"),
  dark = base + theme_ggchord_dark() + labs(title = "dark")
)) +
  layout_fusion_grid(ncol = 3)
