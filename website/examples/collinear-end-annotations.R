library(ggchord)

seqs <- data.frame(seq_id = c("Fragment_A", "Fragment_B"), length = c(120, 95))
links <- data.frame(
  seq_id = "Fragment_A", start = 20, end = 55,
  seq_id2 = "Fragment_B", start2 = 15, end2 = 50
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(orientation = c(Fragment_A = 1, Fragment_B = -1), gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  annotation_seq_end_line(ends = "both", length = 4.5, colour = "grey30") +
  annotation_seq_end_label(ends = "both", labels = c(start = "5'", end = "3'"), size = 3.2) +
  geom_seq_label(aes(label = seq_id), anchor = "center",
                 label_layout = label_layout_fixed(side = "positive", offset = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_collinear(fit = "labels", clip = "off")
