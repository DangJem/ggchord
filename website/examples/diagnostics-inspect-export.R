library(ggchord)
library(ggplot2)

# Run physical layout diagnostics, export resolved layout geometry, and map alignment positions
seq_df <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
sig_df <- data.frame(seq_id = c("A", "A", "B", "B"), pos = c(20, 80, 15, 65), y = c(12, 34, 8, 28))

p <- ggchord(seq_df, aes(seq_id = seq_id, length = length)) +
  geom_seq(id = auto_id()) +
  layout_track("signal", side = "positive", thickness = 8, gap = 2) +
  geom_track_line(aes(seq_id = seq_id, pos = pos, y = y), data = sig_df, track = "signal", inherit.aes = FALSE) +
  coord_collinear()

diag_report <- diagnose_ggchord(p, width = 6, height = 4, units = "in", action = "report")
layout_export <- export_ggchord_layout(p, width = 6, height = 4, units = "in")
shared_ylim <- track_limits(list(p), tracks = "signal")

# Map source residue positions to alignment columns on a real gapped alignment
aln_file <- system.file("extdata", "tutorial", "opuntia-aligned.fasta", package = "ggchord")
aln <- read_aligned_fasta(aln_file, alphabet = "DNA")
first_id <- unique(alignment_cells(aln)$seq_id)[1]
mapped_cols <- map_alignment_position(
  aln,
  positions = data.frame(seq_id = first_id, pos = c(320, 340, 360)),
  from = "source", to = "alignment"
)

list(
  diagnostics_ok = diag_report$ok,
  exported_components = names(layout_export),
  shared_signal_limits = shared_ylim,
  mapped_alignment_columns = mapped_cols
)
