library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("Focal", "Partner"), length = c(100, 85))
hits <- data.frame(seq_id = "Focal", start = 20, end = 52, seq_id2 = "Partner", start2 = 18, end2 = 48)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous(
    breaks = c(1, 25, 50, 75, 100),
    guide = guide_seq_axis(
      sequences = "Focal", side = "negative",
      theme = theme(
        axis.line = element_line(colour = "#B54F39", linewidth = 0.7),
        axis.ticks = element_line(colour = "#B54F39", linewidth = 0.6),
        axis.text = element_text(colour = "#B54F39", face = "bold")
      )
    )
  ) +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 42, fit = "labels", clip = "off")
