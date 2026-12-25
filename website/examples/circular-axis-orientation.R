library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pTick", length = 6000) |> as_ggchord_seq(topology = "circular")
base <- ggchord(seq_df) +
  geom_seq(linewidth = 1.2, colour = "grey30") +
  coord_circular(radius = 0.80, fit = "labels") +
  theme_ggchord_plasmid()

ggchord_fusion(list(
  horiz = base + scale_seq_continuous(breaks = c(1, 1500, 3000, 4500),
    labels = scales::label_number(scale = 1e-3, suffix = " kb"),
    guide = guide_seq_axis(orientation = "horizontal")) + labs(title = '"horizontal"'),
  par = base + scale_seq_continuous(breaks = c(1, 1500, 3000, 4500),
    labels = scales::label_number(scale = 1e-3, suffix = " kb"),
    guide = guide_seq_axis(orientation = "parallel")) + labs(title = '"parallel"'),
  perp = base + scale_seq_continuous(breaks = c(1, 1500, 3000, 4500),
    labels = scales::label_number(scale = 1e-3, suffix = " kb"),
    guide = guide_seq_axis(orientation = "perpendicular")) + labs(title = '"perpendicular"')
)) +
  layout_fusion_grid(ncol = 3)
