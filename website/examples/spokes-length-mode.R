library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("Long", "Med", "Short"), length = c(200, 100, 50))
hits <- data.frame(
  seq_id = "Long", start = c(20, 100), end = c(44, 124),
  seq_id2 = c("Med", "Short"), start2 = c(10, 10), end2 = c(34, 34)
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
  prop = base +
    layout_sequences(length_mode = "proportional") +
    coord_spokes(inner_radius = 0.22, fit = "labels", clip = "off") +
    labs(title = 'length_mode = "proportional"'),
  equal = base +
    layout_sequences(length_mode = "equal") +
    coord_spokes(inner_radius = 0.22, fit = "labels", clip = "off") +
    labs(title = 'length_mode = "equal"')
)) +
  layout_fusion_grid(ncol = 2)
