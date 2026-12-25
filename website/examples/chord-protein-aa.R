library(ggchord)

prot_seqs <- protein_seq_data_example
prot_links <- protein_ribbon_data_example

ggchord(prot_seqs, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = prot_links, alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), seq_unit = "aa", linewidth = 1.2) +
  geom_seq_label(aes(label = seq_id), label_layout = label_fixed(offset = 7)) +
  scale_colour_sequence(guide = "none") +
  scale_seq_continuous("Position (aa)") +
  coord_chord(fit = "labels")
