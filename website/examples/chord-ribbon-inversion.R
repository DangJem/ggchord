library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
same_dir <- data.frame(
  seq_id = "A", start = 20, end = 45,
  seq_id2 = "B", start2 = 25, end2 = 50,
  strand = "+", strand2 = "+"
)
inv_dir <- data.frame(
  seq_id = "A", start = 20, end = 45,
  seq_id2 = "B", start2 = 25, end2 = 50,
  strand = "+", strand2 = "-"
)

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  layout_sequences(gap = 18) +
  coord_chord(fit = "labels")

ggchord_fusion(list(
  fwd = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = same_dir, fill = "#2A837C", alpha = 0.5
  ) + labs(title = "strand2 = '+' (parallel)"),
  rev = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = inv_dir, fill = "#C84B3B", alpha = 0.5
  ) + labs(title = "strand2 = '-' (inverted twist)")
)) +
  layout_fusion_grid(ncol = 2)
