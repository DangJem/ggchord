# @section source
library(ggchord)
library(ggplot2)
library(dplyr)
library(scales)

prot_file <- system.file(
  "extdata", "tutorial", "protein-aligned.fasta",
  package = "ggchord"
)
prot_aln <- read_aligned_fasta(prot_file, alphabet = "AA")

# Select eight diverse plant chalcone synthase (CHS) paralogs across columns 306-365
row_meta <- data.frame(
  raw_id = c(
    "gi|12644515|sp|Q9MBB1|CHSY_EQU",
    "gi|12644514|sp|Q9MB41|CHS2_IPO",
    "gi|12644512|sp|Q9MB39|CHS4_IPO",
    "gi|12644511|sp|Q9MB38|CHS6_IPO",
    "gi|12644513|sp|Q9MB40|CHS3_IPO",
    "gi|13925890|gb|AAK49457.1|",
    "gi|13774971|gb|AAK39113.1|AF35",
    "gi|13936399|dbj|BAB47196.1|"
  ),
  clean_id = c(
    "Equisetum CHSY",
    "Ipomoea CHS2",
    "Ipomoea CHS4",
    "Ipomoea CHS6",
    "Ipomoea CHS3",
    "Plant AAK49457",
    "Plant AAK39113",
    "Plant BAB47196"
  ),
  stringsAsFactors = FALSE
)

cells <- alignment_cells(prot_aln) |>
  filter(row_id %in% row_meta$raw_id, column >= 306, column <= 365) |>
  left_join(row_meta, by = c("row_id" = "raw_id")) |>
  mutate(row_id = clean_id, seq_id = clean_id)

col_stats <- alignment_statistics(cells) |>
  mutate(conservation_pct = pmax(0, pmin(100, 100 * (1 - entropy / log2(20)))))

# Mark the conserved catalytic His303 motif and Asn336 active-site loop
motif_track <- data.frame(column = 306:365) |>
  mutate(
    region = case_when(
      column == 319 ~ "His303 (catalytic)",
      column >= 319 & column <= 330 ~ "HPGGPAILDQVE motif",
      column == 352 ~ "Asn336 (catalytic)",
      column >= 350 & column <= 360 ~ "Active-site loop",
      TRUE ~ NA_character_
    )
  ) |>
  filter(!is.na(region))
# @step source data head(col_stats[, c("column", "n_nongap", "n_gap", "consensus", "conservation_pct")], 8)

# @section plot
# Soft low-saturation editorial biochemical amino-acid palette
soft_aa <- c(
  A = "#EAD5A3", V = "#EAD5A3", I = "#EAD5A3", L = "#EAD5A3", M = "#E4C482",
  F = "#E2B986", W = "#D9AC76", Y = "#E4C594",
  S = "#A9D8CC", T = "#A9D8CC", N = "#97CFC2", Q = "#97CFC2",
  K = "#A7C5E4", R = "#A7C5E4", H = "#B9D1EC",
  D = "#EAB3AA", E = "#EAB3AA",
  C = "#E3A645", G = "#D7DFDD", P = "#CEBCDE"
)

motif_palette <- c(
  "His303 (catalytic)" = "#C84B3B",
  "HPGGPAILDQVE motif" = "#DF9F42",
  "Asn336 (catalytic)" = "#8E3B63",
  "Active-site loop" = "#2A837C"
)

# @section grid-core
grid_overview <- ggchord(
  cells,
  aes(
    seq_id = seq_id, row_id = row_id, column = column, pos = pos,
    letter = letter, alphabet = alphabet, alignment_id = alignment_id
  )
) +
  geom_grid(alpha = 0.88, size = 3.05) +
  scale_fill_residue("AA", values = soft_aa, guide = "none") +
  geom_consensus(size = 3.05) +
  geom_logo(method = "bits") +
# @section tracks-layout
  layout_track("conservation", side = "top", thickness = 11.5, gap = 2.0) +
  geom_track_col(
    aes(x = column, y = conservation_pct, fill = conservation_pct),
    data = col_stats, track = "conservation",
    colour = NA, width = 0.78, inherit.aes = FALSE
  ) +
  scale_for(
    scale_fill_gradient(
      name = "Conservation (%)",
      low = "#DAE9E5", high = "#0D6B64",
      limits = c(55, 100), oob = squish,
      guide = guide_colorbar(order = 1, barwidth = unit(34, "mm"), barheight = unit(3.0, "mm"))
    ),
    tracks = "conservation"
  ) +
  scale_for(
    scale_y_continuous("Cons. %", limits = c(0, 100), breaks = c(0, 50, 100)),
    tracks = "conservation"
  ) +
  layout_track("motif", side = "bottom", thickness = 4.2, gap = 1.6) +
  geom_track_tile(
    aes(x = column, y = 0.5, fill = region),
    data = motif_track, track = "motif",
    height = 0.86, width = 0.94, colour = "#FFFCF5", linewidth = 0.25,
    inherit.aes = FALSE
  ) +
  scale_for(
    scale_fill_manual(
      name = "Functional site",
      values = motif_palette,
      breaks = c("His303 (catalytic)", "HPGGPAILDQVE motif", "Asn336 (catalytic)", "Active-site loop"),
      guide = guide_legend(order = 2, nrow = 1)
    ),
    tracks = "motif"
  ) +
  scale_for(
    scale_y_continuous(NULL, limits = c(0, 1), breaks = NULL),
    tracks = "motif"
  ) +
  scale_seq_discrete(breaks = seq(306, 365, by = 5)) +
  layout_grid(
    order = row_meta$clean_id,
    columns_per_line = 30,
    block_gap = 6.8
  ) +
  coord_grid(ratio = 1.0, clip = "off") +
  labs(
    title = "Chalcone synthase (CHS) catalytic active-site alignment",
    subtitle = "Eight plant CHS paralogs (columns 306–365) · Biochemical palette, 4.3-bit protein logo, Shannon conservation & catalytic motifs",
    x = "Alignment column"
  ) +
  theme_ggchord_publication(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.spacing.x = unit(5, "mm"),
    legend.title = element_text(size = 9.2, face = "bold"),
    legend.text = element_text(size = 8.4),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 9.0, colour = "#506466", hjust = 0.5),
    plot.title.position = "plot",
    axis.text.y = element_text(size = 8.8),
    axis.text.x = element_text(size = 8.2),
    plot.margin = margin(10, 14, 8, 12)
  )

grid_overview
