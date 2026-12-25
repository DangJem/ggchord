library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
hits <- data.frame(
  seq_id = "A", start = c(20, 56), end = c(44, 78),
  seq_id2 = "B", start2 = c(24, 50), end2 = c(48, 72),
  identity_pct = c(95, 82)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, alpha = 0.62
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_fill_identity_pct(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 34, fit = "labels", clip = "off")

ggchord_fusion(list(
  min = base + theme_ggchord_minimal() + labs(title = "minimal"),
  pub = base + theme_ggchord_publication() + labs(title = "publication"),
  dark = base + theme_ggchord_dark() + labs(title = "dark")
)) +
  layout_fusion_grid(ncol = 3)
