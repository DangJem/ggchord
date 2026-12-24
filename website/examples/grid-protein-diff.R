library(ggchord)
library(ggplot2)
library(dplyr)

# Highlight amino-acid substitutions relative to a reference row with dot-diff mode
prot_file <- system.file("extdata", "tutorial", "protein-aligned.fasta", package = "ggchord")
prot_aln <- read_aligned_fasta(prot_file, alphabet = "AA")

pick <- c(
  "gi|12644515|sp|Q9MBB1|CHSY_EQU" = "Equisetum CHSY",
  "gi|12644514|sp|Q9MB41|CHS2_IPO" = "Ipomoea CHS2",
  "gi|12644513|sp|Q9MB40|CHS3_IPO" = "Ipomoea CHS3",
  "gi|13925890|gb|AAK49457.1|"     = "Plant AAK49457",
  "gi|13774971|gb|AAK39113.1|AF35" = "Plant AAK39113",
  "gi|13936399|dbj|BAB47196.1|"    = "Plant BAB47196"
)

cells <- alignment_cells(prot_aln) |>
  filter(row_id %in% names(pick), column >= 1, column <= 44) |>
  mutate(row_id = unname(pick[row_id]), seq_id = row_id)

col_stats <- alignment_statistics(cells) |>
  mutate(occupancy_pct = 100 * n_nongap / n_total)

ggchord(
  cells,
  aes(
    seq_id = seq_id, row_id = row_id, column = column, pos = pos,
    letter = letter, alphabet = alphabet, alignment_id = alignment_id
  )
) +
  geom_grid(reference = "Equisetum CHSY", alpha = 0.85, size = 2.9) +
  scale_fill_residue("AA", palette = "chemistry", guide = "none") +
  geom_consensus(size = 2.9) +
  layout_track("occ", side = "top", thickness = 9, gap = 2.0) +
  geom_track_col(
    aes(x = column, y = occupancy_pct),
    data = col_stats, track = "occ",
    fill = "#2F6F7E", colour = NA, width = 0.78, inherit.aes = FALSE
  ) +
  scale_for(scale_y_continuous("Obs %", limits = c(0, 100), breaks = c(0, 50, 100)), tracks = "occ") +
  scale_seq_discrete(breaks = seq(1, 44, by = 5)) +
  layout_grid(order = unname(pick), columns_per_line = 22, block_gap = 6) +
  coord_grid(ratio = 1.0, clip = "off") +
  labs(x = "Alignment column (N-terminal indel region)") +
  theme_ggchord_publication(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "#FFFCF5", colour = NA),
    panel.background = element_blank(),
    axis.line = element_blank()
  )
