library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "pRep", length = 2000) |> as_ggchord_seq(topology = "circular")
repeats <- data.frame(
  seq_id = c("pRep", "pRep"), start = c(150, 950), end = c(310, 1110),
  seq_id2 = c("pRep", "pRep"), start2 = c(1200, 1620), end2 = c(1360, 1780),
  repeat_type = c("Direct repeat", "Inverted repeat")
)

ggchord(seq_df) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = repeat_type),
    data = repeats, alpha = 0.58
  ) +
  geom_seq(shape = "double", thickness = 1.5, colour = "grey30") +
  scale_fill_manual(name = "Intra-ring link",
                    values = c("Direct repeat" = "#2A837C", "Inverted repeat" = "#B54F39")) +
  coord_circular(radius = 0.85, fit = "labels") +
  theme_ggchord_plasmid()
