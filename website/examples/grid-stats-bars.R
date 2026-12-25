library(ggchord)
library(ggplot2)

aln <- as_ggchord_alignment(
  c(
    Ref  = "MVTVEEVRKAQRAEGP",
    Seq2 = "MVTVEEIRKAQRAEGP",
    Seq3 = "M-TVEEIRKAQ-AEGP",
    Seq4 = "MVTADEVRKAQRAEG-"
  ),
  alphabet = "AA", alignment_id = "stat"
)

col_stats <- transform(
  alignment_statistics(aln, margin = "column"),
  conservation = 100 * (1 - ifelse(is.na(entropy), 0, entropy) / log2(20))
)

ggchord(aln) +
  geom_grid() +
  scale_fill_residue("AA", palette = "clustalx_static", guide = "none") +
  geom_consensus() +
  layout_track("cons", side = "top", thickness = 12, gap = 2) +
  geom_track_col(aes(pos = column, y = conservation, fill = conservation),
                 data = col_stats, track = "cons", inherit.aes = FALSE) +
  scale_for(scale_fill_signal("Cons. (%)"), tracks = "cons") +
  scale_for(scale_y_continuous("Cons. (%)", limits = c(0, 100)), tracks = "cons") +
  coord_grid(ratio = 1.0)
