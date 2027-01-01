library(ggchord)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1", "OQ646790.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
wins <- data.frame(
  instance_id = keep,
  seq_id = keep,
  start = c(20000, 1000, 5000),
  end = c(55000, 32090, 42000)
)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85) |>
  inner_join(wins |> select(seq_id, w1 = start, w2 = end), by = "seq_id") |>
  inner_join(wins |> select(seq_id2 = seq_id, v1 = start, v2 = end), by = "seq_id2") |>
  filter(start >= w1, end <= w2, start2 >= v1, end2 <= v2)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = wins) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits, avoid = "smooth", alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_break(shape = "double_slash", size = 3.2) +
  geom_seq_label(aes(label = seq_id), anchor = "end",
                 label_layout = label_layout_fixed(offset_along = 6)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct(name = "Identity (%)") +
  scale_seq_continuous(labels = scales::label_comma()) +
  coord_spokes(start_angle = 20, inner_radius = 0.25, fit = "labels", clip = "off")
