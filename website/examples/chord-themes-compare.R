library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hit <- data.frame(seq_id = "A", start = 20, end = 45, seq_id2 = "B", start2 = 25, end2 = 50)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 16) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, fill = "#2A837C", alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  min = base + theme_ggchord_minimal() + labs(title = "theme_ggchord_minimal()"),
  pub = base + theme_ggchord_publication() + labs(title = "theme_ggchord_publication()"),
  dark = base + theme_ggchord_dark() + labs(title = "theme_ggchord_dark()")
)) +
  layout_fusion_grid(ncol = 3)
