library(ggchord)
library(ggplot2)

seq_df <- data.frame(seq_id = "R", length = 100) |> as_ggchord_seq(topology = "circular")
genes <- data.frame(seq_id = "R", start = c(5, 38), end = c(32, 68), strand = c("+", "-"))

base <- ggchord(seq_df) +
  geom_seq(linewidth = 1.2, colour = "grey30") +
  geom_gene(aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
            data = genes, position = position_offset(-3.0)) +
  scale_fill_strand(guide = "none") +
  scale_seq_continuous(breaks = c(1, 25, 50, 75))

ggchord_fusion(list(
  cw0 = base + coord_circular(start_angle = 0, direction = "clockwise", fit = "labels") + labs(title = 'start_angle = 0, "clockwise"'),
  cw90 = base + coord_circular(start_angle = 90, direction = "clockwise", fit = "labels") + labs(title = 'start_angle = 90, "clockwise"'),
  ccw = base + coord_circular(start_angle = 0, direction = "counterclockwise", fit = "labels") + labs(title = 'start_angle = 0, "counterclockwise"')
)) +
  layout_fusion_grid(ncol = 3)
