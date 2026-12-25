library(ggchord)

seq_df <- data.frame(seq_id = "pLoop", length = 1200) |> as_ggchord_seq(topology = "circular")
loops <- data.frame(
  seq_id = "pLoop", pos = c(120, 480, 820),
  seq_id2 = "pLoop", pos2 = c(640, 980, 1080),
  interaction = c("Promoter-Enhancer", "Operator loop", "Terminator contact")
)

ggchord(seq_df) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = interaction),
    data = loops, linewidth = 1.0,
    arrow = grid::arrow(length = grid::unit(2.4, "mm"), type = "closed")
  ) +
  geom_seq(shape = "double", thickness = 1.5, colour = "grey30") +
  geom_seq_label_circle_center(aes(label = "Regulatory\ncontacts")) +
  coord_circular(radius = 0.85, fit = "labels") +
  theme_ggchord_plasmid()
