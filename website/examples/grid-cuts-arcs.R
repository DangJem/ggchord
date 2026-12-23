library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(
    Ref  = "GGAATTCC-ATGCTAG",
    Mut1 = "GGAATTCC-ATGCGAG",
    Mut2 = "GGAA-TCC-ATGCTAG"
  ),
  alphabet = "DNA",
  alignment_id = "motif"
)
cells <- alignment_cells(aln)
stats <- alignment_statistics(cells)
stats$nongap_pct <- 100 * stats$n_nongap / stats$n_total

pairs_arc <- data.frame(
  seq_id = "Ref", row_id = "Ref", pos = 2,
  seq_id2 = "Ref", row_id2 = "Ref", pos2 = 7
)

cut_ev <- data.frame(
  seq_id = "Ref", row_id = "Ref", b1 = 2, b2 = 6
)

ggchord(
  cells,
  aes(
    seq_id = seq_id, row_id = row_id, column = column, pos = pos,
    letter = letter, alphabet = alphabet, alignment_id = alignment_id
  )
) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_consensus() +
  layout_track("occ", side = "top", thickness = 10, gap = 2) +
  geom_track_col(
    aes(x = column, y = nongap_pct),
    data = stats, track = "occ",
    fill = "#2F6F7E", colour = NA, width = 0.78, inherit.aes = FALSE
  ) +
  scale_y_continuous("Obs (%)", limits = c(0, 100), breaks = c(0, 50, 100)) +
  geom_cuts(
    aes(seq_id = seq_id, row_id = row_id, boundary = b1, boundary2 = b2),
    data = cut_ev, coord_space = "column",
    colour = "#B54F39", linewidth = 0.85, inherit.aes = FALSE
  ) +
  geom_link_line(
    aes(
      seq_id = seq_id, row_id = row_id, pos = pos,
      seq_id2 = seq_id2, row_id2 = row_id2, pos2 = pos2
    ),
    data = pairs_arc, route = "arc", coord_space = "column",
    colour = "#762A83", linewidth = 0.7, inherit.aes = FALSE
  ) +
  scale_seq_discrete(breaks = seq(1, 16, by = 2)) +
  coord_grid(ratio = 1.05, clip = "off") +
  theme_ggchord_minimal() +
  theme(axis.line = element_blank())
