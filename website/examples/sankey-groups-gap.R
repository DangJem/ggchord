library(ggchord)
library(ggplot2)

seqs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(80, 75, 85, 70),
  clade = c("Clade A", "Clade A", "Clade B", "Clade B")
)
hits <- data.frame(
  seq_id = c("A1", "A2", "B1"), start = c(18, 25, 20), end = c(45, 52, 46),
  seq_id2 = c("A2", "B1", "B2"), start2 = c(20, 22, 18), end2 = c(47, 48, 44)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(
    group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    gap = 6, group_gap = 22
  ) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.48
  ) +
  geom_seq_arrow(aes(colour = clade), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_manual(name = "Clade", values = c("Clade A" = "#2A837C", "Clade B" = "#B54F39")) +
  scale_seq_continuous(guide = "none") +
  coord_sankey(column_gap = 46, fit = "labels", clip = "off")
