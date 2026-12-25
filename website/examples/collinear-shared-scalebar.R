library(ggchord)
library(ggplot2)

# Share one global ruler across aligned rows and add a physical scalebar and break mark
seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 850))
links <- data.frame(seq_id = "A", start = 180, end = 420, seq_id2 = "B", start2 = 220, end2 = 460)
breaks <- data.frame(seq_id = "A", pos = 680)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = links, alpha = 0.5
  ) +
  geom_seq(shape = "band", thickness = 1.6) +
  geom_seq_break(aes(seq_id = seq_id, pos = pos), data = breaks, shape = "zigzag", size = 3.2, colour = "#B84738", inherit.aes = FALSE) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1) +
  annotation_seq_scalebar(length = 200, label = "200 bp", location = "bottomright") +
  scale_seq_continuous("Position (bp)", guide = guide_seq_axis(placement = "shared")) +
  layout_sequences(gap = 16) +
  coord_collinear(align = "start", fit = "labels")
