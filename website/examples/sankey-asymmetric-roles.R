library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(100, 85))
hits <- data.frame(seq_id = "A", start = 20, end = 52, seq_id2 = "B", start2 = 15, end2 = 47)
q_sites <- data.frame(seq_id = "A", instance_id = "left:A", pos = c(24, 38, 48), kind = "Query SNP")
s_genes <- data.frame(seq_id = "B", instance_id = "right:B", start = 18, end = 64, strand = "+")

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2),
    data = hits, tip = "to", tip_length = 2.8, avoid = "smooth", alpha = 0.5
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.1) +
  geom_site(
    aes(seq_id = seq_id, instance_id = instance_id, pos = pos, colour = kind),
    data = q_sites, shape = "diamond", size = 3.0, side = "negative"
  ) +
  geom_gene(
    aes(seq_id = seq_id, instance_id = instance_id, start = start, end = end, strand = strand, fill = strand),
    data = s_genes, id = "sg", position = position_offset(2.8)
  ) +
  geom_seq_label(aes(label = seq_id)) +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_strand(name = "Subject CDS"), layers = "sg") +
  layout_sequences(gap = 12) +
  coord_sankey(column_gap = 46, fit = "labels", clip = "off")
