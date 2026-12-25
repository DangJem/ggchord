library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pAxis", length = 4800) |> as_ggchord_seq(topology = "circular")
base <- ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.5, colour = "grey30") +
  coord_circular(radius = 0.82, fit = "labels") +
  theme_ggchord_plasmid()

ggchord_fusion(list(
  pos_side = base + scale_seq_continuous(breaks = c(1, 1200, 2400, 3600), guide = guide_seq_axis(side = "positive")) +
    labs(title = 'side = "positive"'),
  neg_side = base + scale_seq_continuous(breaks = c(1, 1200, 2400, 3600), guide = guide_seq_axis(side = "negative")) +
    labs(title = 'side = "negative"')
)) +
  layout_fusion_grid(ncol = 2)
