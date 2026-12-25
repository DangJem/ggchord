library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(1000, 600))
windows <- data.frame(
  instance_id = c("A_left", "A_right", "B_full"),
  seq_id = c("A", "A", "B"),
  start = c(1, 600, 1),
  end = c(320, 1000, 600)
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = windows, gap = 14) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  s1 = base + geom_seq_break(shape = "slash", size = 3.4) + labs(title = 'shape = "slash"'),
  s2 = base + geom_seq_break(shape = "double_slash", size = 3.4) + labs(title = 'shape = "double_slash"'),
  s3 = base + geom_seq_break(shape = "zigzag", size = 3.4) + labs(title = 'shape = "zigzag"')
)) +
  layout_fusion_grid(ncol = 3)
