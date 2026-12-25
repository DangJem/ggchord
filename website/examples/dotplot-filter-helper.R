library(ggchord)
library(ggplot2)

seqs <- flagship_dotplot_example$seq_data
raw_links <- flagship_dotplot_example$links

kept <- filter_ggchord_links(
  raw_links,
  min_identity_pct = 90,
  min_length = 1500,
  drop_self_links = TRUE,
  sort_by = "alignment_length"
)

p_raw <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = raw_links, linewidth = 0.8
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot() +
  labs(title = paste0("All HSPs (n = ", nrow(raw_links), ")"))

p_filt <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = kept, linewidth = 1.1
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot() +
  labs(title = paste0("filter_ggchord_links() (n = ", nrow(kept), ")"))

ggchord_fusion(list(raw = p_raw, filt = p_filt)) +
  layout_fusion_grid(ncol = 2, gap = 5)
