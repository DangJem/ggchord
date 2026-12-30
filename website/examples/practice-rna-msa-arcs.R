# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

# Load real Rfam RF00005 tRNA seed alignment (8 tRNAs, 77 columns) and SS_cons base pairs
msa_path <- system.file(
  "extdata", "practice", "rfam_trna_msa.fasta",
  package = "ggchord"
)
pair_path <- system.file(
  "extdata", "practice", "rfam_trna_pairs.tsv",
  package = "ggchord"
)

trna_aln <- read_aligned_fasta(msa_path, alphabet = "RNA")
cells <- alignment_cells(trna_aln)
top_row <- unique(cells$seq_id)[1L]

stem_levels <- c("Acceptor stem", "D-stem", "Anticodon stem", "T-arm stem")
pairs <- read.delim(pair_path, stringsAsFactors = FALSE) |>
  mutate(
    seq_id = top_row,
    seq_id2 = top_row,
    stem = factor(stem, levels = stem_levels)
  )

col_stats <- alignment_statistics(cells) |>
  mutate(conservation_pct = pmax(0, pmin(100, 100 * (1 - entropy / log2(4)))))
# @step inputs data head(pairs, 10)

# @section plot
rna_palette <- c(
  A = "#D97706",
  C = "#0284C7",
  G = "#15803D",
  U = "#E11D48"
)

stem_palette <- c(
  "Acceptor stem"  = "#0F766E",
  "D-stem"         = "#2563EB",
  "Anticodon stem" = "#DC2626",
  "T-arm stem"     = "#9333EA"
)

p <- ggchord(
  cells,
  aes(seq_id = seq_id, pos = column, letter = letter, source_pos = pos)
) +
  geom_grid(alphabet = "RNA", alpha = 0.32, size = 2.15) +
  scale_fill_residue("RNA", values = rna_palette, guide = "none") +
  geom_consensus(size = 2.15) +
  geom_logo(method = "bits") +
  # Draw all 21 canonical Rfam SS_cons cloverleaf base-pairing arcs above the alignment
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = stem),
    data = pairs,
    route = "arc",
    coord_space = "column",
    side = "positive",
    linewidth = 0.72,
    alpha = 0.88,
    id = "ss_arcs"
  ) +
  scale_for(
    scale_colour_manual(
      name = "tRNA cloverleaf stem",
      values = stem_palette,
      guide = guide_legend(nrow = 1)
    ),
    layers = "ss_arcs"
  ) +
  layout_track("conservation", side = "bottom", thickness = 10, gap = 2.5) +
  geom_track_col(
    aes(pos = column, y = conservation_pct, fill = conservation_pct),
    data = col_stats,
    track = "conservation",
    colour = NA,
    id = "cons_bars"
  ) +
  scale_for(
    scale_fill_gradient(
      name = "Conservation (%)",
      low = "#CBD5E1",
      high = "#1E3A8A",
      limits = c(0, 100),
      breaks = c(0, 50, 100),
      guide = guide_colorbar(barwidth = unit(34, "mm"), barheight = unit(3.2, "mm"))
    ),
    layers = "cons_bars"
  ) +
  scale_for(
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100), name = "Cons.%"),
    tracks = "conservation"
  ) +
  coord_grid() +
  theme_ggchord_minimal() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 8.0),
    legend.title = element_text(size = 8.4, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 8.6, colour = "grey35", hjust = 0),
    plot.margin = margin(10, 14, 10, 12)
  ) +
  labs(
    title = "Rfam tRNA multiple sequence alignment with cloverleaf base-pairing arcs",
    subtitle = "RF00005 seed alignment (8 tRNAs, 77 columns, CC0); 21 Watson-Crick SS_cons arcs, bits logo, consensus, and conservation"
  )
p
