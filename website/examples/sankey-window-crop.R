library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
hits <- data.frame(
  seq_id = "A", start = c(180, 320), end = c(340, 440),
  seq_id2 = "B", start2 = c(220, 460), end2 = c(380, 580)
)
wins <- data.frame(
  instance_id = c("A_win", "B_full"),
  seq_id = c("A", "B"),
  start = c(120, 1),
  end = c(480, 800)
)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.52
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 10) +
  coord_sankey(column_gap = 38, fit = "labels", clip = "off")

ggchord_fusion(list(
  full = base + labs(title = "Full length (A: 1..1000)"),
  crop = base +
    layout_sequences(windows = wins, gap = 10) +
    geom_seq_break(shape = "double_slash", size = 3.2) +
    labs(title = "Windowed (A: 120..480, true ticks)")
)) +
  layout_fusion_grid(ncol = 2)
