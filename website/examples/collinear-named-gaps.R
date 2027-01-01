library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 90, 80))
links <- data.frame(
  seq_id = c("A", "B"),
  start = c(20, 30),
  end = c(50, 60),
  seq_id2 = c("B", "C"),
  start2 = c(25, 20),
  end2 = c(55, 50)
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
  even = base +
    layout_sequences(gap = 14) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Uniform gap = 14 mm"),
  named = base +
    layout_sequences(gap = c(A = 6, B = 28)) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = "Named gap = c(A = 6, B = 28)")
)) +
  layout_fusion_grid(ncol = 2)
