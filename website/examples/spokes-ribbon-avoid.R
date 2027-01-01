library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B", "C"), length = c(100, 100, 80))
hits <- data.frame(seq_id = "A", start = 15, end = 70, seq_id2 = "B", start2 = 15, end2 = 70)
genes <- data.frame(seq_id = c("A", "B"), start = c(32, 32), end = c(48, 48), strand = c("+", "+"))

base <- ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.0, colour = "grey30") +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, position = position_lanes_strand()
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 8)) +
  scale_fill_strand(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")

ggchord_fusion(list(
  none = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, avoid = "none", fill = "#2A837C", alpha = 0.55
  ) + labs(title = 'avoid = "none"'),
  smooth = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, avoid = "smooth", fill = "#2A837C", alpha = 0.55
  ) + labs(title = 'avoid = "smooth"')
)) +
  layout_fusion_grid(ncol = 2)
