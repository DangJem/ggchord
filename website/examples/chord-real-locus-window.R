library(ggchord)
library(dplyr)

keep <- c("MT108731.1", "MT118296.1")
seqs <- genome_comparison_example$sequences |>
  filter(seq_id %in% keep) |>
  select(seq_id, length)
hits <- genome_comparison_example$links |>
  filter(seq_id %in% keep, seq_id2 %in% keep, identity_pct >= 85)
windows <- data.frame(
  instance_id = c("MT108731.1_win", "MT118296.1_win"),
  seq_id = keep,
  start = c(20000, 1000),
  end = c(55000, 32090)
)
hits_win <- hits |>
  filter(
    (seq_id == "MT108731.1" & start >= 20000 & end <= 55000) |
    (seq_id == "MT118296.1" & start >= 1000 & end <= 32090)
  ) |>
  filter(
    (seq_id2 == "MT108731.1" & start2 >= 20000 & end2 <= 55000) |
    (seq_id2 == "MT118296.1" & start2 >= 1000 & end2 <= 32090)
  )

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = windows, gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2, fill = identity_pct),
    data = hits_win, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_break(shape = "double_slash", size = 3.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct() +
  coord_chord(fit = "labels")
