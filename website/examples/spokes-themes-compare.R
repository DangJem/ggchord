library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 80, 90))
hits <- data.frame(
  seq_id = "A", start = c(20, 58), end = c(44, 80),
  seq_id2 = c("B", "C"), start2 = c(24, 28), end2 = c(48, 50),
  identity_pct = c(95, 82)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, alpha = 0.6
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_fill_identity_pct(guide = "none") +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")

ggchord_fusion(list(
  min = base + theme_ggchord_minimal() + labs(title = "minimal"),
  pub = base + theme_ggchord_publication() + labs(title = "publication"),
  dark = base + theme_ggchord_dark() + labs(title = "dark")
)) +
  layout_fusion_grid(ncol = 3)
