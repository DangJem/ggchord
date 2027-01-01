library(ggplot2)
library(ggchord)

seqs <- data.frame(
  seq_id = c("Locus_A", "Locus_B", "Locus_C"),
  length = c(1000, 850, 1200)
)
genes <- data.frame(
  seq_id = c("Locus_A", "Locus_A", "Locus_B", "Locus_B", "Locus_C", "Locus_C"),
  start = c(180, 520, 420, 120, 680, 260),
  end = c(380, 740, 620, 310, 880, 480),
  strand = c("+", "-", "+", "+", "+", "-"),
  role = c("Anchor (recA)", "Flank", "Anchor (recA)", "Flank", "Anchor (recA)", "Flank")
)
anchors <- data.frame(
  seq_id = c("Locus_A", "Locus_B", "Locus_C"),
  pos = c(280, 520, 780)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = role),
    data = genes
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.08,
                 label_layout = label_layout_fixed(offset = 0, offset_along = -3)) +
  scale_fill_manual(name = NULL, values = c("Anchor (recA)" = "#B54F39", "Flank" = "#709AA6")) +
  layout_sequences(gap = 14) +
  coord_collinear(anchor = anchors, fit = "labels", clip = "off")
