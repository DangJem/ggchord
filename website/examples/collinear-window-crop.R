library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
links <- data.frame(
  seq_id = "A", start = 180, end = 340,
  seq_id2 = "B", start2 = 220, end2 = 380
)
wins <- data.frame(
  instance_id = c("A_win", "B_full"),
  seq_id = c("A", "B"),
  start = c(120, 1),
  end = c(480, 800)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none")

ggchord_fusion(list(
  full = base +
    layout_sequences(gap = 18) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Full length (A: 1..1000)"),
  crop = base +
    layout_sequences(windows = wins, gap = 18) +
    geom_seq_break(shape = "double_slash", size = 3.2) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Windowed (A: 120..480, true ticks)")
)) +
  layout_fusion_grid(ncol = 2)
