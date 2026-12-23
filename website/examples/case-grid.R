# @section source
library(ggchord)
library(ggplot2)
library(dplyr)

aln_file <- system.file(
  "extdata", "tutorial", "opuntia-aligned.fasta",
  package = "ggchord"
)
alignment <- read_aligned_fasta(aln_file, alphabet = "DNA")

cells <- alignment_cells(alignment) |>
  filter(column >= 335, column <= 384) |>
  mutate(
    accession = sub("^.*\\|([A-Z0-9]+\\.\\d+)\\|.*$", "\\1", row_id),
    row_id = accession,
    seq_id = accession
  )

col_stats <- alignment_statistics(cells) |>
  mutate(
    conservation = 1 - entropy / 2,
    occupancy_pct = 100 * n_nongap / n_total
  )

# Highlight observed indel boundary transitions in column space on row 1
indel_cuts <- data.frame(
  seq_id = "AF191659.1",
  row_id = "AF191659.1",
  b1 = 342,
  b2 = 344
)
# @step source data head(col_stats[, c("column", "n_nongap", "n_gap", "consensus", "conservation")], 8)

# @section plot
grid_overview <- ggchord(
  cells,
  aes(
    seq_id = seq_id, row_id = row_id, column = column, pos = pos,
    letter = letter, alphabet = alphabet, alignment_id = alignment_id
  )
) +
  geom_grid(alpha = 0.92) +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_consensus() +
  geom_logo(method = "bits") +
  layout_track("conservation", side = "top", thickness = 10, gap = 2.2) +
  geom_track_col(
    aes(x = column, y = occupancy_pct),
    data = col_stats, track = "conservation",
    fill = "#2F6F7E", colour = NA, width = 0.78, inherit.aes = FALSE
  ) +
  scale_y_continuous("Obs (%)", limits = c(0, 100), breaks = c(0, 50, 100)) +
  geom_cuts(
    aes(seq_id = seq_id, row_id = row_id, boundary = b1, boundary2 = b2),
    data = indel_cuts, coord_space = "column",
    colour = "#B54F39", linewidth = 0.75, inherit.aes = FALSE
  ) +
  scale_seq_discrete(breaks = seq(335, 384, by = 5)) +
  layout_grid(
    columns_per_line = 25,
    block_gap = 6
  ) +
  coord_grid(ratio = 1.05, clip = "off") +
  labs(
    title = "Opuntia chloroplast DNA alignment (columns 335-384)",
    x = "Alignment column"
  ) +
  theme_ggchord_minimal() +
  theme(
    axis.line = element_blank(),
    plot.title = element_text(size = 11, face = "bold", margin = margin(b = 5)),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 7.8),
    plot.margin = margin(6, 8, 6, 6)
  )

grid_overview
