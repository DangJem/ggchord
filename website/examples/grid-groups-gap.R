library(ggchord)
library(ggplot2)

seqs <- data.frame(
  seq_id = c("Hu1", "Hu2", "Ms1", "Ms2"),
  clade = c("Primate", "Primate", "Rodent", "Rodent"),
  sequence = c("MVTVEEVRKAQR", "MVTVEEIRKAQR", "MVTADEVRKAQR", "MVTADEVKKTQR")
)
aln <- as_ggchord_alignment(
  setNames(seqs$sequence, seqs$seq_id),
  alphabet = "AA", alignment_id = "grp"
)

clade_map <- c(Hu1 = "Primate", Hu2 = "Primate", Ms1 = "Rodent", Ms2 = "Rodent")

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("AA", palette = "clustalx_static", guide = "none") +
  geom_consensus() +
  layout_grid(
    group_by = seq_groups(by = clade_map, order = c("Primate", "Rodent")),
    group_gap = 2.0
  ) +
  geom_seq_group_label(side = "right", bracket = TRUE, angle = -90) +
  coord_grid(ratio = 1.0, clip = "off") +
  theme(plot.margin = margin(10, 44, 10, 10))
