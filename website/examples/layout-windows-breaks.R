library(ggplot2)
library(ggchord)

seqs <- data.frame(
  seq_id = c("Phage_A", "Phage_B"),
  length = c(1000, 900)
)
windows <- data.frame(
  instance_id = c("Phage_A_left", "Phage_A_right", "Phage_B"),
  seq_id = c("Phage_A", "Phage_A", "Phage_B"),
  start = c(1, 550, 1),
  end = c(400, 1000, 900),
  row_id = c("Phage_A", "Phage_A", "Phage_B")
)
links <- data.frame(
  seq_id = "Phage_A", start = 120, end = 340,
  seq_id2 = "Phage_B", start2 = 200, end2 = 420,
  strand = "+", strand2 = "-"
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(
    order = c("Phage_A_left", "Phage_A_right", "Phage_B"),
    orientation = c(Phage_B = -1),
    windows = windows,
    gap = 20,
    segment_gap = 5
  ) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, fill = "#5C8F8B", alpha = 0.5, gap = c(Phage_A = 1.2, Phage_B = 5.5)
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_break(shape = "double_slash", size = 3) +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = seq_id),
    data = data.frame(seq_id = "Phage_A", instance_id = "Phage_A_left"),
    anchor = "start", hjust = 1,
    label_layout = label_layout_fixed(offset = 0, offset_along = -4)
  ) +
  geom_seq_label(
    aes(seq_id = seq_id, instance_id = instance_id, label = seq_id),
    data = data.frame(seq_id = "Phage_B", instance_id = "Phage_B"),
    anchor = "end", hjust = 1,
    label_layout = label_layout_fixed(offset = 0, offset_along = -4)
  ) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
