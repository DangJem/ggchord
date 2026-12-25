library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "Amplicon", length = 120)
regions <- data.frame(seq_id = "Amplicon", start = 28, end = 88, label = "Target locus")
primers <- data.frame(seq_id = "Amplicon", start = c(28, 76), end = c(40, 88), strand = c("+", "-"))
sites <- data.frame(seq_id = "Amplicon", pos = c(48, 50, 52, 70), kind = c("SNP", "SNP", "SNP", "Restriction"))

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_region(
    aes(seq_id = seq_id, start = start, end = end, fill = label),
    data = regions, thickness = 10, alpha = 0.22
  ) +
  geom_seq_arrow(linewidth = 1.1, colour = "grey30") +
  geom_primer(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = primers, fill = "#2A6B8F", thickness = 2.2,
    position = position_lanes_strand(clearance = 2.5)
  ) +
  geom_site(
    aes(seq_id = seq_id, pos = pos, colour = kind),
    data = sites, shape = "diamond", size = 2.8, side = "positive",
    position = position_spread(side = "positive", max_displacement = 24, padding = 0.6)
  ) +
  scale_fill_manual(name = NULL, values = c("Target locus" = "#D59B17")) +
  scale_colour_manual(name = "Site", values = c(SNP = "#B54F39", Restriction = "#2A837C")) +
  coord_collinear(fit = "labels", clip = "off")
