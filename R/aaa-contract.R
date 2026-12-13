# Standard addresses are independent of drawing geometry. Used by the plot
# boundary and by the field dictionary; optional columns do not imply defaults.
ggchord_schema <- list(
  reference = list(required = c("seq_id", "length"),
    optional = c("seq_unit", "topology", "alphabet")),
  feature = list(required = c("seq_id", "start", "end"),
    optional = c("strand", "feature_id", "type", "label", "segments")),
  site = list(required = c("seq_id", "pos"),
    optional = c("feature_id", "strand", "label")),
  cut = list(required = c("seq_id", "pos"),
    optional = c("cut_top", "cut_bottom", "cut_status")),
  point_link = list(required = c("seq_id", "pos", "seq_id2", "pos2"),
    optional = c("link_id", "row_id", "row_id2")),
  interval_link = list(required = c("seq_id", "start", "end", "seq_id2", "start2", "end2"),
    optional = c("strand", "strand2", "direction", "identity_pct", "alignment_length")),
  point_signal = list(required = c("seq_id", "pos"),
    optional = c("value")),
  interval_signal = list(required = c("seq_id", "start", "end"),
    optional = c("value")),
  residue = list(required = c("seq_id", "pos", "letter", "alphabet"),
    optional = c("instance_id")),
  grid = list(required = c("seq_id", "row_id", "column", "pos", "letter", "alphabet"),
    optional = c("is_gap", "seq_unit")),
  alignment = list(required = c("alignment_id", "seq_id", "row_id", "column", "pos", "letter", "alphabet"),
    optional = c("is_gap", "strand")),
  window = list(required = c("instance_id", "seq_id", "start", "end"),
    optional = c("orientation"))
)
