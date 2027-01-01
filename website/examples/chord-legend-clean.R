library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
hits <- data.frame(seq_id = "A", start = 15, end = 45, seq_id2 = "B", start2 = 20, end2 = 50, identity_pct = 90)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        fill = identity_pct, colour = seq_id),
    data = hits, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(name = "Sequence") +
  scale_fill_identity_pct(name = "Identity (%)") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  all_keys = base + labs(title = "Default legend participation"),
  clean = ggchord(ref, aes(seq_id = seq_id, length = length)) +
    layout_sequences(gap = 18) +
    geom_link_ribbon(
      aes(seq_id = seq_id, start = start, end = end,
          seq_id2 = seq_id2, start2 = start2, end2 = end2,
          fill = identity_pct, colour = seq_id),
      data = hits, alpha = 0.55,
      show.legend = c(fill = TRUE, colour = FALSE)
    ) +
    geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
    geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
    scale_colour_sequence(name = "Sequence") +
    scale_fill_identity_pct(name = "Identity (%)") +
    coord_chord(fit = "labels") +
    labs(title = "show.legend = c(fill = TRUE, colour = FALSE)")
)) +
  layout_fusion_grid(ncol = 2)
