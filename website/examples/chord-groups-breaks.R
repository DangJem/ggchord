library(ggchord)
library(ggplot2)

# Separate two clades with group_gap, group brackets, offset ribbon ends, and a break mark
seqs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(100, 90, 100, 85),
  clade = c("Clade A", "Clade A", "Clade B", "Clade B")
)
links <- data.frame(
  seq_id = c("A1", "A2"), start = c(20, 15), end = c(45, 40),
  seq_id2 = c("B1", "B2"), start2 = c(30, 25), end2 = c(55, 50)
)
breaks <- data.frame(seq_id = "A1", pos = 65)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B"))) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, position = position_offset_ends(offset = 1.5, offset2 = 1.5), alpha = 0.5
  ) +
  geom_seq(aes(colour = clade), linewidth = 1.5) +
  geom_seq_break(aes(seq_id = seq_id, pos = pos), data = breaks, shape = "slash", size = 3.2, colour = "#24363A", inherit.aes = FALSE) +
  geom_seq_label(aes(label = seq_id), label_layout = label_fixed(side = "positive", offset = 3.5)) +
  geom_seq_group_label(bracket = TRUE, side = "outside", label_layout = label_fixed(offset = 9.5)) +
  scale_seq_continuous(guide = "none") +
  coord_chord(angular_gap = 10, group_gap = 28, fit = "labels", clip = "off")
