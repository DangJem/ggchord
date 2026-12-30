# @section inputs
library(ggchord)
library(ggplot2)
library(dplyr)

jaspar_path <- system.file(
  "extdata", "practice", "jaspar_MA0139.1_CTCF.jaspar",
  package = "ggchord"
)
raw_lines <- readLines(jaspar_path)
matrix_lines <- raw_lines[!startsWith(raw_lines, ">") & nzchar(trimws(raw_lines))]

# Parse the JASPAR 4 x 19 nucleotide count matrix into a canonical frequency table
parse_jaspar_row <- function(line) {
  base <- sub("\\s+\\[.*$", "", trimws(line))
  body <- sub("^.*\\[\\s*(.*?)\\s*\\].*$", "\\1", line)
  counts <- as.integer(strsplit(trimws(body), "\\s+")[[1]])
  data.frame(
    column = seq_along(counts),
    letter = base,
    count = counts,
    stringsAsFactors = FALSE
  )
}

pfm_fwd <- bind_rows(lapply(matrix_lines, parse_jaspar_row)) |>
  group_by(column) |>
  mutate(
    n_canonical = sum(count),
    frequency = count / n_canonical,
    alphabet = "DNA"
  ) |>
  ungroup()

# Construct exact reverse-complement PFM (reverse columns 19..1 and swap A<->T, C<->G)
rc_map <- c(A = "T", T = "A", C = "G", G = "C")
n_cols <- max(pfm_fwd$column)
pfm_rev <- pfm_fwd |>
  mutate(
    column = n_cols + 1L - column,
    letter = unname(rc_map[letter])
  ) |>
  arrange(column, letter)

# Compute per-column Shannon information content in bits (max 2.0 bits for DNA)
calc_ic <- function(df) {
  df |>
    group_by(column) |>
    summarise(
      bits = 2 + sum(ifelse(frequency > 0, frequency * log2(frequency), 0)),
      top_base = letter[which.max(frequency)],
      .groups = "drop"
    )
}

ic_fwd <- calc_ic(pfm_fwd)
ic_rev <- calc_ic(pfm_rev)

# Build one-row consensus grids so coord_grid() pairs the logo with exact column rulers
aln_fwd <- as_ggchord_alignment(
  c("CTCF 5'->3'" = paste(ic_fwd$top_base, collapse = "")),
  alphabet = "DNA"
)
aln_rev <- as_ggchord_alignment(
  c("CTCF 3'->5' (RC)" = paste(ic_rev$top_base, collapse = "")),
  alphabet = "DNA"
)
# @step inputs data head(ic_fwd, 6)

# @section plot
dna_pal <- c(A = "#2F855A", C = "#2B6CB0", G = "#D69E2E", T = "#C53030")

make_logo_panel <- function(aln, pfm, ic, title_text) {
  ggchord(aln) +
    geom_grid(alphabet = "DNA", alpha = 0.22, size = 3.2) +
    scale_fill_residue("DNA", values = dna_pal, guide = "none") +
    geom_logo(data = pfm, method = "bits", alphabet = "DNA") +
    layout_track("ic", side = "top", thickness = 11, gap = 2.0) +
    geom_track_col(
      aes(pos = column, y = bits, fill = bits),
      data = ic, track = "ic",
      colour = NA, width = 0.72, inherit.aes = FALSE
    ) +
    scale_for(scale_y_continuous(name = "Bits", limits = c(0, 2.05)), tracks = "ic") +
    scale_for(
      scale_fill_gradient(name = "Info (bits)", low = "#CBD5E1", high = "#1E3A8A", limits = c(0, 2)),
      tracks = "ic"
    ) +
    layout_grid(columns_per_line = 19) +
    coord_grid() +
    labs(title = title_text) +
    theme_ggchord_publication()
}

p_fwd <- make_logo_panel(aln_fwd, pfm_fwd, ic_fwd, "JASPAR MA0139.1 · Human CTCF forward motif (5'->3')")
p_rev <- make_logo_panel(aln_rev, pfm_rev, ic_rev, "Exact reverse-complement profile (3'->5')")

ggchord_fusion(
  list(forward = p_fwd, reverse = p_rev),
  layout = layout_fusion_grid(nrow = 2, heights = c(1, 1), gap = 5),
  guides = "collect"
)
