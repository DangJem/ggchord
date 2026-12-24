library(ggchord)
library(ggplot2)
library(dplyr)

# Assign sequences to two clades and restrict two records to focused windows
grouped_seqs <- genome_comparison_example$sequences |>
  select(seq_id, length) |>
  mutate(
    clade = ifelse(seq_id %in% c("MT108731.1", "MT118296.1"), "Clade A", "Clade B")
  )

win_breaks <- data.frame(
  seq_id = c("MT108731.1", "OQ646790.1"),
  pos = c(5000, 12000),
  stringsAsFactors = FALSE
)

ggchord(grouped_seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(group_by = seq_groups(by = "clade", order = c("Clade A", "Clade B"))) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      strand = strand, strand2 = strand2, fill = identity_pct
    ),
    data = genome_comparison_example$links,
    position = position_offset_ends(offset = 1.4, offset2 = 1.4),
    alpha = 0.5, colour = NA
  ) +
  scale_fill_identity_pct(name = "Identity (%)") +
  geom_seq(aes(colour = clade), linewidth = 1.5) +
  scale_colour_manual(
    name = "Clade",
    values = c("Clade A" = "#B84738", "Clade B" = "#236B78")
  ) +
  geom_seq_break(
    aes(seq_id = seq_id, pos = pos),
    data = win_breaks, shape = "slash", size = 3.2, colour = "#24363A",
    inherit.aes = FALSE
  ) +
  geom_seq_label(
    aes(label = seq_id),
    size = 2.9,
    label_layout = label_fixed(side = "positive", offset = 4.5, orientation = "tangent")
  ) +
  geom_seq_group_label(
    bracket = TRUE, side = "outside",
    size = 3.3, fontface = "bold", colour = "#24363A",
    label_layout = label_fixed(offset = 11.5, orientation = "tangent")
  ) +
  scale_seq_continuous(guide = "none") +
  coord_chord(angular_gap = 9, group_gap = 24, fit = "labels", clip = "off") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom"
  )
