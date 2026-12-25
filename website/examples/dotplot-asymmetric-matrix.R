library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- flagship_dotplot_example$seq_data
links_all <- flagship_dotplot_example$links
links_nonself <- filter_ggchord_links(links_all, drop_self_links = TRUE)

p_all <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links_all, linewidth = 0.9
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot() +
  labs(title = "All pairs (4 x 4 incl. self)")

p_ns <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links_nonself, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot() +
  labs(title = "drop_self_links = TRUE")

ggchord_fusion(list(all = p_all, ns = p_ns)) +
  layout_fusion_grid(ncol = 2, gap = 5)
