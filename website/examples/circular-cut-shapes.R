library(ggchord)
library(ggplot2)

fna <- system.file("extdata", "tutorial", "pUC19.fna", package = "ggchord")
seq_df <- read_fasta_lengths(fna, alphabet = "DNA", keep_sequence = TRUE) |>
  as_ggchord_seq(topology = "circular")
cuts <- find_restriction_sites(seq_df, enzymes = c("EcoRI", "BamHI", "HindIII"), circular = TRUE)

base <- ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  scale_seq_continuous(guide = "none") +
  coord_circular(xlim = c(375, 475), fit = "labels") +
  theme_ggchord_plasmid()

ggchord_fusion(list(
  tick = base + geom_cuts(data = cuts, shape = "tick", colour = "#B54F39", size = 3.2) + labs(title = 'shape = "tick"'),
  diamond = base + geom_cuts(data = cuts, shape = "diamond", colour = "#2A837C", size = 3.2) + labs(title = 'shape = "diamond"')
)) +
  layout_fusion_grid(ncol = 2)
