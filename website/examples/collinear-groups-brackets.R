library(ggchord)
library(ggplot2)

seqs <- data.frame(
  seq_id = c("A1", "A2", "B1", "B2"),
  length = c(100, 90, 95, 85),
  clade = c("Clade A", "Clade A", "Clade B", "Clade B")
)
links <- data.frame(
  seq_id = c("A1", "A2"),
  start = c(15, 25),
  end = c(45, 55),
  seq_id2 = c("B1", "B2"),
  start2 = c(20, 30),
  end2 = c(50, 60)
)

ggchord(seqs, aes(seq_id = seq_id, length = length, clade = clade)) +
  layout_sequences(
    group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    gap = 12, group_gap = 22
  ) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.48, inherit.aes = FALSE
  ) +
  geom_seq(aes(fill = clade), shape = "band", thickness = 2.6, colour = "grey25") +
  geom_seq_label(aes(label = seq_id), anchor = "center", colour = "white",
                 fontface = "bold", size = 3.2,
                 label_layout = label_layout_fixed(side = "negative", offset = 0)) +
  geom_seq_group_label(bracket = TRUE, side = "right",
                       label_layout = label_layout_fixed(side = "positive", offset = 8)) +
  scale_fill_manual(name = "Clade", values = c("Clade A" = "#2A837C", "Clade B" = "#C97C4B")) +
  coord_collinear(fit = "labels", clip = "off")
