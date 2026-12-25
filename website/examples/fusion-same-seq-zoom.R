library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = "A", length = 1000)
genes <- data.frame(
  seq_id = "A",
  start = c(120, 260, 350, 720),
  end = c(210, 330, 430, 860),
  strand = c("+", "+", "-", "+")
)

p_full <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(orientation = -1) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = genes, fill = "#2B5C7A"
  ) +
  coord_circular(start_angle = 90) +
  labs(title = "Full sequence (1-1000 bp)")

p_zoom <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(
    windows = data.frame(instance_id = "A_win", seq_id = "A", start = 180, end = 440)
  ) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = genes, fill = "#2B5C7A"
  ) +
  coord_collinear() +
  labs(title = "Windowed view (180-440 bp)")

bridge <- data.frame(
  seq_id = "A", start = 200, end = 420,
  seq_id2 = "A", start2 = 200, end2 = 420
)

ggchord_fusion(list(full = p_full, zoom = p_zoom)) +
  layout_fusion_grid(ncol = 1, heights = c(1.25, 0.8), gap = 8) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      panel_path = "full", panel_path2 = "zoom"
    ),
    data = bridge, fill = "#C84B3B", alpha = 0.22, colour = "#C84B3B", linewidth = 0.35
  )
