library(ggplot2)
library(ggchord)

# Combine a column occupancy track, staggered cut, and pairing arc on a DNA grid
aln <- as_ggchord_alignment(
  c(Ref = "GGAATTCC-ATGCTAG", Mut1 = "GGAATTCC-ATGCGAG", Mut2 = "GGAA-TCC-ATGCTAG"),
  alphabet = "DNA", alignment_id = "motif"
)
cells <- alignment_cells(aln)
stats <- transform(alignment_statistics(cells), nongap_pct = 100 * n_nongap / n_total)
cut_ev <- data.frame(seq_id = "Ref", row_id = "Ref", b1 = 2, b2 = 6)
pairs_arc <- data.frame(seq_id = "Ref", row_id = "Ref", pos = 2, seq_id2 = "Ref", row_id2 = "Ref", pos2 = 7)
motif_src <- data.frame(seq_id = "Mut2", row_id = "Mut2", start = 3, end = 6)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  geom_consensus() +
  layout_track("occ", side = "top", thickness = 10, gap = 2) +
  geom_track_col(aes(pos = column, y = nongap_pct), data = stats, track = "occ", inherit.aes = FALSE) +
  scale_y_continuous("Obs (%)", limits = c(0, 100)) +
  geom_feature(aes(seq_id = seq_id, row_id = row_id, start = start, end = end),
               data = motif_src, coord_space = "source",
               fill = NA, colour = "#187B77", linewidth = 0.9, inherit.aes = FALSE) +
  geom_cuts(aes(seq_id = seq_id, row_id = row_id, boundary = b1, boundary2 = b2),
            data = cut_ev, coord_space = "column", colour = "#B54F39", inherit.aes = FALSE) +
  geom_link_line(aes(seq_id = seq_id, row_id = row_id, pos = pos, seq_id2 = seq_id2, row_id2 = row_id2, pos2 = pos2),
                 data = pairs_arc, route = "arc", coord_space = "column", colour = "#762A83", inherit.aes = FALSE) +
  coord_grid(ratio = 1.05)
