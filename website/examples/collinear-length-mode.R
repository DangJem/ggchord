library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Long", "Short"), length = c(200, 50))
links <- data.frame(
  seq_id = "Long", start = 20, end = 44,
  seq_id2 = "Short", start2 = 10, end2 = 34
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none")

ggchord_fusion(list(
  prop = base +
    layout_sequences(length_mode = "proportional", gap = 18) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = 'length_mode = "proportional"'),
  equal = base +
    layout_sequences(length_mode = "equal", gap = 18) +
    coord_collinear(fit = "labels", clip = "off") +
    labs(title = 'length_mode = "equal"')
)) +
  layout_fusion_grid(ncol = 2)
