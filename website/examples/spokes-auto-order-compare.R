library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- genome_comparison_example$sequences |> select(seq_id, length)
hits <- genome_comparison_example$links |> filter(identity_pct >= 80)
sug <- suggest_sequence_layout(seqs, hits)
scrambled <- c("OQ646790.1", "MT108731.1", "OR222515.1", "MT118296.1")
scrambled_ori <- c("OQ646790.1" = -1, "MT108731.1" = 1, "OR222515.1" = -1, "MT118296.1" = 1)

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, avoid = "smooth", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 14)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct(name = "Identity (%)") +
  scale_seq_continuous(guide = "none")

ggchord_fusion(list(
  raw = base +
    layout_sequences(order = scrambled, orientation = scrambled_ori) +
    coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off") +
    labs(title = "Scrambled order & orientation"),
  auto = base +
    layout_sequences(order = sug$order, orientation = sug$orientation) +
    coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off") +
    labs(title = "suggest_sequence_layout()")
)) +
  layout_fusion_grid(ncol = 2)
