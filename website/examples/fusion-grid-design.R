library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
links <- data.frame(
  seq_id = "A", start = c(120, 560), end = c(320, 760),
  seq_id2 = "B", start2 = c(100, 460), end2 = c(300, 660),
  strand = "+", strand2 = c("+", "-")
)

p_ov <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = links, fill = "#269B82", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_chord(fit = "labels") +
  labs(title = "Overview (chord)")

p_top <- ggchord(seqs[1, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(colour = "#E64B35", linewidth = 1) +
  coord_collinear() +
  labs(title = "Sequence A")

p_bot <- ggchord(seqs[2, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(colour = "#233E4A", linewidth = 1) +
  coord_collinear() +
  labs(title = "Sequence B")

design <- matrix(
  c("ov", "top",
    "ov", "bot"),
  nrow = 2, byrow = TRUE
)

ggchord_fusion(list(ov = p_ov, top = p_top, bot = p_bot), guides = "collect") +
  layout_fusion_grid(design = design, widths = c(1.15, 1), heights = c(1, 1), gap = 6)
