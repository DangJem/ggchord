library(ggchord)

seq_df <- data.frame(seq_id = "pShapes", length = 1000) |> as_ggchord_seq(topology = "circular")
f_arrow <- data.frame(seq_id = "pShapes", start = 60, end = 280, strand = "+", label = "arrow_block")
f_flush <- data.frame(seq_id = "pShapes", start = 340, end = 540, strand = "-", label = "arrow_flush")
f_block <- data.frame(seq_id = "pShapes", start = 620, end = 780, strand = ".", label = "block")
f_mark <- data.frame(seq_id = "pShapes", pos = 890, label = "diamond")

ggchord(seq_df) +
  geom_seq(shape = "double", thickness = 1.4, colour = "grey30") +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand),
               data = f_arrow, shape = "arrow_block", fill = "#2A837C", thickness = 4.0,
               position = position_offset(-4.0)) +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand),
               data = f_flush, shape = shape_spec("arrow_flush", head_length = 2.6),
               fill = "#B54F39", thickness = 4.0, position = position_offset(-4.0)) +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand),
               data = f_block, shape = "block", fill = "#D59B17", thickness = 3.6,
               position = position_offset(-4.0)) +
  geom_site(aes(seq_id = seq_id, pos = pos), data = f_mark, shape = "diamond",
            size = 3.6, fill = "#4E8BA6", side = "negative", position = position_offset(-4.0)) +
  geom_seq_label_circle_center(aes(label = "shape presets\non a ring")) +
  coord_circular(radius = 0.85, fit = "labels") +
  theme_ggchord_plasmid()
