library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(S1 = "GGAATTCCATGCTAG", S2 = "GGAA-TCCATGCTAG", S3 = "GGAATTCCATGCGAG", S4 = "GG--TTCCATGCGAG"),
  alphabet = "DNA", alignment_id = "lr"
)
row_stats <- transform(
  alignment_statistics(aln, margin = "row"),
  nongap = n_nongap,
  gap_pct = 100 * gap_fraction
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("DNA", palette = "nucleotide", guide = "none") +
  layout_track("row_len", side = "right", thickness = 16, gap = 3) +
  geom_track_col(aes(seq_id = seq_id, y = nongap), data = row_stats,
                 track = "row_len", fill = "#2B5C7A", inherit.aes = FALSE) +
  scale_for(scale_y_continuous("Bases", limits = c(0, 16)), tracks = "row_len") +
  layout_track("row_gap", side = "left", thickness = 12, gap = 3) +
  geom_track_col(aes(seq_id = seq_id, y = gap_pct), data = row_stats,
                 track = "row_gap", fill = "#B54F39", inherit.aes = FALSE) +
  scale_for(scale_y_continuous("Gap %", limits = c(0, 25)), tracks = "row_gap") +
  coord_grid(ratio = 1.0)
