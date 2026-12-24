library(ggchord)
library(ggplot2)
library(dplyr)

# Group four genomes along both dotplot axes and compare exact k-mers with HSP segments
grouped_seqs <- genome_comparison_example$sequences |>
  select(seq_id, length, sequence) |>
  mutate(clade = ifelse(seq_id %in% c("MT108731.1", "MT118296.1"), "Clade A", "Clade B"))

kmer_hits <- find_kmer_matches(
  grouped_seqs, grouped_seqs,
  k = 17, strand = "both"
) |>
  filter(seq_id != seq_id2)

ggchord(grouped_seqs, aes(seq_id = seq_id, length = length)) +
  layout_dotplot(
    x_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    y_group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B")),
    x_gap = 0.03, y_gap = 0.03,
    x_group_gap = 0.09, y_group_gap = 0.09
  ) +
  geom_dotplot_point(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2),
    data = kmer_hits, colour = "#7D9AA0", alpha = 0.35, size = 0.35,
    inherit.aes = FALSE
  ) +
  geom_dotplot_segment(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, colour = identity_pct
    ),
    data = genome_comparison_example$links, linewidth = 0.9, inherit.aes = FALSE
  ) +
  scale_colour_identity_pct(name = "HSP identity (%)") +
  geom_seq_group_label(
    axis = "x", side = "top", bracket = TRUE,
    size = 3.0, fontface = "bold", colour = "#24363A"
  ) +
  geom_seq_group_label(
    axis = "y", side = "right", bracket = TRUE,
    size = 3.0, fontface = "bold", colour = "#24363A"
  ) +
  coord_dotplot(clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    legend.position = "bottom"
  )
