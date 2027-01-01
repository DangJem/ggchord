library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
regions <- data.frame(seq_id = "A", start = 25, end = 65, label = "Island")
sites <- data.frame(seq_id = c("A", "A", "A", "B"), pos = c(40, 42, 44, 50), kind = c("SNP", "SNP", "SNP", "Motif"))

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end, fill = label),
    data = regions, thickness = 10, alpha = 0.22
  ) +
  geom_seq_arrow(linewidth = 1.1, colour = "grey30") +
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = kind),
    data = sites, shape = "diamond", size = 2.8, side = "positive",
    position = position_spread(side = "positive", max_displacement = 22, padding = 0.6)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_fill_manual(name = NULL, values = c(Island = "#D59B17")) +
  scale_colour_manual(name = "Site", values = c(SNP = "#B54F39", Motif = "#2A837C")) +
  coord_spokes(start_angle = 45, inner_radius = 0.25, fit = "labels", clip = "off")
