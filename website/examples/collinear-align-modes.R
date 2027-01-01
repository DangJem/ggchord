library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 60, 85))
links <- data.frame(
  seq_id = c("A", "B"), start = c(20, 15), end = c(45, 40),
  seq_id2 = c("B", "C"), start2 = c(15, 30), end2 = c(40, 55)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 4)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 12)

ggchord_fusion(list(
  start = base + coord_collinear(align = "start", fit = "labels", clip = "off") + labs(title = 'align = "start"'),
  center = base + coord_collinear(align = "center", fit = "labels", clip = "off") + labs(title = 'align = "center"'),
  end = base + coord_collinear(align = "end", fit = "labels", clip = "off") + labs(title = 'align = "end"')
)) +
  layout_fusion_grid(ncol = 3)
