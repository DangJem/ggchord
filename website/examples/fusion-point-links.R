library(ggplot2)
library(ggchord)

seqs <- data.frame(seq_id = c("Plasmid", "Locus"), length = c(100, 80))

p_ring <- ggchord(seqs[1, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_site(
    aes(seq_id = seq_id, pos = pos),
    data = data.frame(seq_id = "Plasmid", pos = c(20, 45, 72)),
    shape = "circle", size = 2.8, fill = "#B54F39", colour = "#FFFFFF"
  ) +
  coord_circular()

p_row <- ggchord(seqs[2, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_site(
    aes(seq_id = seq_id, pos = pos),
    data = data.frame(seq_id = "Locus", pos = c(15, 42, 68)),
    shape = "circle", size = 2.8, fill = "#2B5C7A", colour = "#FFFFFF"
  ) +
  coord_collinear(axis = "y")

pts <- data.frame(
  seq_id = "Plasmid", pos = c(20, 45, 72), panel_path = "ring",
  seq_id2 = "Locus", pos2 = c(15, 42, 68), panel_path2 = "row"
)

ggchord_fusion(list(ring = p_ring, row = p_row)) +
  layout_fusion_grid(ncol = 2, widths = c(1.2, 1)) +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2,
        panel_path = panel_path, panel_path2 = panel_path2),
    data = pts, colour = "#4B6B7A", linewidth = 0.7
  )
