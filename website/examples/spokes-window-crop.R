library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(1000, 800, 900))
hits <- data.frame(
  seq_id = "A", start = c(180, 320), end = c(340, 440),
  seq_id2 = c("B", "C"), start2 = c(220, 260), end2 = c(380, 380)
)
wins <- data.frame(
  instance_id = c("A_win", "B_full", "C_full"),
  seq_id = c("A", "B", "C"),
  start = c(120, 1, 1),
  end = c(480, 800, 900)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 5)) +
  scale_colour_sequence(guide = "none")

ggchord_fusion(list(
  full = base +
    coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off") +
    labs(title = "Full length (A: 1..1000)"),
  crop = base +
    layout_sequences(windows = wins) +
    geom_seq_break(shape = "double_slash", size = 3.2) +
    coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off") +
    labs(title = "Windowed (A: 120..480, true ticks)")
)) +
  layout_fusion_grid(ncol = 2)
