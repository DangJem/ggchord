library(ggchord)
library(ggplot2)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))

p_a <- ggchord(seqs[1, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(colour = "#2B5C7A", linewidth = 1.1) +
  coord_collinear() +
  labs(title = "A (width 2)") +
  theme(panel.background = element_rect(fill = "#F4F7F8", colour = "#B9C9CF", linewidth = 0.4))

p_b <- ggchord(seqs[2, , drop = FALSE], aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(colour = "#B54F39", linewidth = 1.1) +
  coord_collinear() +
  labs(title = "B (width 1)") +
  theme(panel.background = element_rect(fill = "#FAF4F1", colour = "#D9B9AE", linewidth = 0.4))

p_c <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_chord(fit = "labels") +
  labs(title = "C (bottom, height 1.4)") +
  theme(panel.background = element_rect(fill = "#F5F7F4", colour = "#BECBB8", linewidth = 0.4))

design <- matrix(
  c("a", "b",
    "c", NA_character_),
  nrow = 2, byrow = TRUE
)

ggchord_fusion(list(a = p_a, b = p_b, c = p_c), guides = "collect") +
  layout_fusion_grid(design = design, widths = c(2, 1), heights = c(1, 1.4), gap = 6)
