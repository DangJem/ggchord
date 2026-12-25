library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = "R", length = 120)
feats <- data.frame(
  seq_id = "R",
  start = c(15, 25, 35, 65, 72, 80),
  end = c(40, 50, 55, 90, 95, 100),
  strand = c("+", "+", "-", "+", "-", "+"),
  grp = c("Core", "Core", "Mobile", "Core", "Mobile", "Mobile")
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.1) +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  auto = base + geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = grp),
    data = feats, position = position_lanes(side = "negative")
  ) + labs(title = "position_lanes()"),
  group = base + geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = grp),
    data = feats, position = position_lanes_group(by = "grp", side = "negative")
  ) + labs(title = "position_lanes_group()")
)) +
  layout_fusion_grid(ncol = 2)
