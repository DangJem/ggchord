library(ggplot2)
library(ggchord)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
genes <- data.frame(
  seq_id = c("A", "A", "B"),
  start = c(120, 500, 180), end = c(340, 740, 420),
  strand = c("+", "-", "+")
)
links <- data.frame(
  seq_id = "A", start = c(100, 520), end = c(360, 760),
  seq_id2 = "B", start2 = c(150, 480), end2 = c(410, 720),
  identity_pct = c(96, 84)
)
gc_sig <- data.frame(
  seq_id = rep(c("A", "B"), c(10, 8)),
  pos = c(seq(50, 950, by = 100), seq(50, 750, by = 100)),
  gc = c(44, 48, 56, 61, 53, 47, 52, 58, 49, 45, 46, 54, 60, 55, 49, 44, 51, 47)
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = links, id = "hits", alpha = 0.55
  ) +
  geom_seq() +
  geom_gene(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, fill = strand),
    data = genes, id = "genes"
  ) +
  layout_track("gc", side = "positive", thickness = 10, gap = 2) +
  geom_track_area(
    aes(seq_id = seq_id, pos = pos, y = gc),
    data = gc_sig, track = "gc", fill = "#2B5C7A", alpha = 0.35
  ) +
  scale_for(scale_fill_strand(name = "Strand"), layers = "genes") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_for(scale_y_continuous("GC (%)", limits = c(0, 75)), tracks = "gc") +
  layout_sequences(gap = 20) +
  coord_collinear(fit = "labels", clip = "off") +
  theme(plot.margin = margin(8, 12, 8, 22))
