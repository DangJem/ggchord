library(ggchord)

ref <- data.frame(seq_id = c("Source", "Target"), length = c(100, 90))
links <- data.frame(
  seq_id = c("Source", "Source"), start = c(12, 58), end = c(34, 80),
  seq_id2 = c("Target", "Target"), start2 = c(18, 48), end2 = c(40, 72)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, fill_mode = "endpoint",
    fill_from = "#2A6B8F", fill_to = "#C97C4B",
    tip = "to", tip_length = 3.2, alpha = 0.72
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
