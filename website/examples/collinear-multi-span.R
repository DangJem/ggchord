library(ggchord)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(120, 90, 60))
hits <- data.frame(
  seq_id = c("A", "B", "A"),
  start = c(15, 20, 75),
  end = c(45, 40, 90),
  seq_id2 = c("B", "C", "C"),
  start2 = c(50, 35, 10),
  end2 = c(80, 50, 25),
  pair = c("A-B (31 bp)", "B-C (21 vs 16 bp)", "A-C (16 bp)")
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = pair),
    data = hits, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 16) +
  coord_collinear(fit = "labels", clip = "off")
