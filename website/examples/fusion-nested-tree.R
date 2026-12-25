library(ggchord)
library(ggplot2)
library(tibble)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
hit <- data.frame(
  seq_id = "A", start = 200, end = 460,
  seq_id2 = "B", start2 = 180, end2 = 440
)

p_arc <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_chord(fit = "labels") +
  labs(title = "upper / arc")

p_spoke <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_spokes(inner_radius = 0.28, fit = "labels") +
  labs(title = "upper / spoke")

# Local guide boundary inside the nested upper composition
upper <- ggchord_fusion(list(arc = p_arc, spoke = p_spoke), guides = "keep") +
  layout_fusion_grid(ncol = 2, gap = 5)

lower <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hit, fill = "#269B82", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_collinear() +
  labs(title = "lower (collinear)")

# List-column panel_path addresses a child inside the nested composition
bridge <- tibble(
  seq_id = "A", start = 200, end = 460, panel_path = list(c("upper", "arc")),
  seq_id2 = "A", start2 = 200, end2 = 460, panel_path2 = list("lower")
)

ggchord_fusion(list(upper = upper, lower = lower)) +
  layout_fusion_grid(ncol = 1, heights = c(1.15, 1), gap = 8) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, panel_path = panel_path,
      seq_id2 = seq_id2, start2 = start2, end2 = end2, panel_path2 = panel_path2
    ),
    data = bridge, fill = "#C84B3B", alpha = 0.22, colour = "#C84B3B", linewidth = 0.35
  )
