library(ggchord)

seqs <- data.frame(seq_id = c("Source", "Target"), length = c(100, 90))
hits <- data.frame(
  seq_id = "Source", start = c(16, 56), end = c(38, 80),
  seq_id2 = "Target", start2 = c(22, 46), end2 = c(44, 70)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, fill_mode = "endpoint",
    fill_from = "#2A6B8F", fill_to = "#C97C4B",
    tip = "to", tip_length = 3.2, alpha = 0.75
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 46, fit = "labels", clip = "off")
