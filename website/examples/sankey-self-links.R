library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
links <- data.frame(
  seq_id = c("A", "A", "B"),
  start = c(15, 62, 25),
  end = c(35, 82, 48),
  seq_id2 = c("A", "B", "B"),
  start2 = c(45, 18, 50),
  end2 = c(65, 38, 72),
  kind = c("Self (A -> A)", "Cross (A -> B)", "Self (B -> B)")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = kind),
    data = links, tip = "to", tip_length = 2.8, alpha = 0.58
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_manual(
    name = "Link type",
    values = c("Self (A -> A)" = "#2A837C", "Cross (A -> B)" = "#D59B17", "Self (B -> B)" = "#6B5B95")
  ) +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 45, fit = "labels", clip = "off")
