library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- genome_comparison_example$sequences |>
  select(seq_id, length) |>
  mutate(clade = ifelse(seq_id %in% c("MT108731.1", "MT118296.1"), "Clade A", "Clade B"))

links <- flagship_dotplot_example$links

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_dotplot(
    x_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    y_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    x_gap = 5000, y_gap = 5000,
    x_group_gap = 22000, y_group_gap = 22000
  ) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, colour = identity_pct),
    data = links, linewidth = 1.0, inherit.aes = FALSE
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  geom_seq_group_label(axis = "x", side = "top", bracket = TRUE) +
  geom_seq_group_label(axis = "y", side = "right", bracket = TRUE) +
  coord_dotplot(clip = "off")
