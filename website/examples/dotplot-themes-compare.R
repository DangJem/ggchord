library(ggchord)
library(ggplot2)

seqs <- flagship_dotplot_example$seq_data
links <- flagship_dotplot_example$links
keep_ids <- c("MT108731.1", "MT118296.1")
seqs <- seqs[seqs$seq_id %in% keep_ids, ]
links <- links[links$seq_id %in% keep_ids & links$seq_id2 %in% keep_ids, ]

p_min <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 9000, y_gap = 9000) +
  coord_dotplot() +
  theme_ggchord_minimal() +
  labs(title = "theme_ggchord_minimal()")

p_pub <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 9000, y_gap = 9000) +
  coord_dotplot() +
  theme_ggchord_publication() +
  labs(title = "theme_ggchord_publication()")

p_dark <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 9000, y_gap = 9000) +
  coord_dotplot() +
  theme_ggchord_dark() +
  labs(title = "theme_ggchord_dark()")

ggchord_fusion(list(min = p_min, pub = p_pub, dark = p_dark)) +
  layout_fusion_grid(ncol = 3, gap = 4)
