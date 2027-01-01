library(ggchord)
library(ggplot2)

seqs <- genome_comparison_example$sequences
raw_links <- genome_comparison_example$links
clean_links <- raw_links |>
  filter_ggchord_links(min_length = 1000, min_identity_pct = 85) |>
  deduplicate_ggchord_links()

base <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 12) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(orientation = "tangent", offset = 5)) +
  scale_colour_sequence(guide = "none") +
  scale_fill_identity_pct(guide = "none") +
  scale_seq_continuous(guide = "none") +
  coord_chord(fit = "labels", clip = "off")

ggchord_fusion(list(
  all_hits = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = raw_links, alpha = 0.45
  ) + labs(title = paste0("All hits (n = ", nrow(raw_links), ")")),
  filtered = base + geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = clean_links, alpha = 0.6
  ) + labs(title = paste0("Filtered (n = ", nrow(clean_links), ")"))
)) +
  layout_fusion_grid(ncol = 2)
