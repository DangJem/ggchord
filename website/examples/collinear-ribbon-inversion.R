library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 100))
fwd <- data.frame(seq_id = "A", start = 20, end = 50, strand = "+", seq_id2 = "B", start2 = 25, end2 = 55, strand2 = "+")
inv <- data.frame(seq_id = "A", start = 20, end = 50, strand = "+", seq_id2 = "B", start2 = 25, end2 = 55, strand2 = "-")

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), anchor = "start",
                 label_layout = label_layout_fixed(side = "positive", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 18) +
  coord_collinear(fit = "labels", clip = "off")

ggchord_fusion(list(
  plus = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2),
    data = fwd, fill = "#2A837C", alpha = 0.5
  ) + labs(title = 'Forward (strand2 = "+")'),
  minus = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end, strand = strand,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, strand2 = strand2),
    data = inv, fill = "#C26D4A", alpha = 0.5
  ) + labs(title = 'Inversion (strand2 = "-")')
)) +
  layout_fusion_grid(ncol = 2)
