library(ggchord)

ref <- data.frame(seq_id = "R", length = 120)
custom_feats <- data.frame(
  seq_id = "R",
  start = c(15, 50, 82),
  end = c(38, 74, 106),
  strand = c("+", "-", "+"),
  label = c("Promoter", "CDS", "Terminator")
)

styled_arrow <- shape_spec(
  name = "arrow_flush",
  head_length = 3.2,
  body_fill = "#2A837C",
  head_fill = "#D59B17"
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  geom_seq_arrow(linewidth = 1.1) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand),
    data = custom_feats, id = "feats",
    shape = styled_arrow, thickness = 3.2,
    position = position_offset(4)
  ) +
  geom_feature_label(
    aes(label = label), layer = "feats",
    label_layout = label_layout_fixed(orientation = "tangent", offset = 3.5)
  ) +
  coord_chord(fit = "labels")
