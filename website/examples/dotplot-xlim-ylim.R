library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- flagship_dotplot_example$seq_data |> filter(seq_id == "MT108731.1")
links <- flagship_dotplot_example$links |>
  filter(seq_id == "MT108731.1", seq_id2 == "MT108731.1")

p_full <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  coord_dotplot() +
  labs(title = "Full self-dotplot")

p_zoom <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.4
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  coord_dotplot(xlim = c(0, 25000), ylim = c(0, 25000)) +
  labs(title = "Zoomed xlim/ylim = 0..25 kb")

ggchord_fusion(list(full = p_full, zoom = p_zoom)) +
  layout_fusion_grid(ncol = 2, gap = 5)
