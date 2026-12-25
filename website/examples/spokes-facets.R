library(ggchord)
library(ggplot2)
library(dplyr)

seqs <- genome_comparison_example$sequences |> select(seq_id, length)
hits <- genome_comparison_example$links |>
  mutate(tier = ifelse(identity_pct >= 90, "Identity >= 90%", "Identity < 90%"))

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, avoid = "smooth", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.0) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct(name = "Identity (%)") +
  scale_seq_continuous(guide = "none") +
  facet_wrap(~tier, ncol = 2) +
  coord_spokes(inner_radius = 0.24, fit = "labels", clip = "off")
