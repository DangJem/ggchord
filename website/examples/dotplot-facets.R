library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- flagship_dotplot_example$seq_data
links <- flagship_dotplot_example$links |>
  mutate(tier = ifelse(identity_pct >= 90, "Identity >= 90%", "Identity < 90%"))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  layout_dotplot(x_gap = 18000, y_gap = 18000) +
  coord_dotplot() +
  facet_wrap(~tier, ncol = 2)
