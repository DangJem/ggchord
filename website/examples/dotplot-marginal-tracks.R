library(ggchord)
library(ggplot2)
library(dplyr)

# Group sequences on both dotplot axes and overlay 17-mers with HSP segments
seqs <- genome_comparison_example$sequences |>
  select(seq_id, length, sequence) |>
  mutate(clade = ifelse(seq_id %in% c("MT108731.1", "MT118296.1"), "Clade A", "Clade B"))

kmers <- find_kmer_matches(seqs, seqs, k = 17, strand = "both") |>
  filter(seq_id != seq_id2)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_dotplot(
    x_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    y_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    x_gap = 7500, y_gap = 7500,
    x_group_gap = 18000, y_group_gap = 18000
  ) +
  geom_dotplot_point(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
    data = kmers, alpha = 0.3, size = 0.35, inherit.aes = FALSE
  ) +
  geom_dotplot_segment(
    aes(seq_id = seq_id, start = start, end = end, seq_id2 = seq_id2, start2 = start2, end2 = end2, strand = strand, strand2 = strand2, colour = identity_pct),
    data = genome_comparison_example$links, linewidth = 0.9, inherit.aes = FALSE
  ) +
  scale_colour_identity_pct(binned = TRUE) +
  geom_seq_group_label(axis = "x", side = "top", bracket = TRUE) +
  geom_seq_group_label(axis = "y", side = "right", bracket = TRUE) +
  coord_dotplot(clip = "off")
