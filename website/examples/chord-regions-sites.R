library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(120, 90))
regions <- data.frame(seq_id = "A", start = 20, end = 65)
sites <- data.frame(seq_id = "A", pos = c(30, 32, 34, 36, 52), kind = c("SNP", "SNP", "SNP", "SNP", "Motif"))

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end),
    data = regions, fill = "#2A837C", alpha = 0.22, thickness = 6
  ) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = kind),
    data = sites, shape = "diamond", size = 2.6,
    position = position_spread(side = "positive", max_displacement = 16, padding = 0.8)
  ) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_manual(name = "Site", values = c(SNP = "#C84B3B", Motif = "#2B5C7A")) +
  coord_chord(fit = "labels")
