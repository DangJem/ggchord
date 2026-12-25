library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "R", length = 1000) |> as_ggchord_seq(topology = "circular")
base <- ggchord(seq_df) +
  scale_seq_continuous(guide = "none") +
  coord_circular(radius = 0.85) +
  theme_ggchord_plasmid()

ggchord_fusion(list(
  line = base + geom_seq(shape = "line", linewidth = 1.2, colour = "#233E4A") + labs(title = 'shape = "line"'),
  band = base + geom_seq(shape = "band", thickness = 3.2, fill = "#2A837C", colour = "grey25") + labs(title = 'shape = "band"'),
  dbl = base + geom_seq(shape = "double", thickness = 2.6, colour = "#233E4A") + labs(title = 'shape = "double"'),
  arr = base + geom_seq_arrow(marker_count = 4, linewidth = 1.2, colour = "#B54F39") + labs(title = "marker_count = 4")
)) +
  layout_fusion_grid(ncol = 2)
