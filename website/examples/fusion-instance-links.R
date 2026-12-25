library(ggchord)
library(ggplot2)
library(tibble)

seqs <- data.frame(seq_id = c("A", "B"), length = c(1000, 800))
hits <- data.frame(
  seq_id = "A", start = 200, end = 480,
  seq_id2 = "B", start2 = 160, end2 = 440,
  strand = "+", strand2 = "+"
)

p_chord <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = hits, fill = "#269B82", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_chord(fit = "labels") +
  labs(title = "Chord (single B)")

p_sankey <- ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_link_ribbon(
    aes(seq_id = seq_id, start = start, end = end,
        seq_id2 = seq_id2, start2 = start2, end2 = end2,
        strand = strand, strand2 = strand2),
    data = hits, fill = "#269B82", alpha = 0.45
  ) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1) +
  coord_sankey(axis = "x") +
  labs(title = "Sankey (left:B & right:B)")

# B appears in both Sankey banks; instance_id2 disambiguates the subject copy
bridge <- tibble(
  seq_id = "B", start = 160, end = 440, panel_path = "chord",
  seq_id2 = "B", start2 = 160, end2 = 440, panel_path2 = "sankey",
  instance_id2 = "right:B"
)

ggchord_fusion(list(chord = p_chord, sankey = p_sankey), guides = "collect") +
  layout_fusion_grid(ncol = 2, widths = c(1, 1.25), gap = 8) +
  geom_link_ribbon(
    aes(
      seq_id = seq_id, start = start, end = end, panel_path = panel_path,
      seq_id2 = seq_id2, start2 = start2, end2 = end2,
      panel_path2 = panel_path2, instance_id2 = instance_id2
    ),
    data = bridge, fill = "#C84B3B", alpha = 0.25, colour = "#C84B3B", linewidth = 0.35
  )
