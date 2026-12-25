library(ggchord)

prots <- data.frame(
  seq_id = c("Kinase_A", "Kinase_B"),
  length = c(350, 310),
  seq_unit = "aa"
)
domains <- data.frame(
  seq_id = c("Kinase_A", "Kinase_B"),
  start = c(40, 28),
  end = c(260, 245),
  strand = "+",
  name = "Catalytic domain"
)
hits <- data.frame(
  seq_id = "Kinase_A", start = 48, end = 248,
  seq_id2 = "Kinase_B", start2 = 34, end2 = 236,
  identity_pct = 88
)

ggchord(prots, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 20) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2, fill = identity_pct),
    data = hits, id = "hits", alpha = 0.55
  ) +
  geom_seq_arrow(aes(colour = seq_id), seq_unit = "aa", linewidth = 1.2) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end),
    data = domains, fill = "#2A837C", alpha = 0.65,
    position = position_lanes(side = "positive", clearance = 2)
  ) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1.15) +
  scale_colour_sequence(guide = "none") +
  scale_for(scale_fill_identity_pct(name = "Identity (%)"), layers = "hits") +
  scale_seq_continuous("Position (aa)") +
  coord_collinear(fit = "labels", clip = "off")
