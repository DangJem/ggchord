library(ggchord)
library(ggplot2)

# Compare built-in feature shape presets, multi-part shape_part() styling, and highlighted regions
seqs <- data.frame(seq_id = c("Presets", "Multi-part"), length = 1000)
regions <- data.frame(seq_id = "Multi-part", start = 150, end = 850)
presets <- data.frame(
  seq_id = "Presets",
  start = c(40, 200, 360, 520, 680, 840),
  end = c(160, 320, 480, 640, 800, 960),
  strand = c("+", "+", "-", ".", "+", "."),
  preset = c("arrow_flush", "arrow_block", "chevron", "block", "triangle", "diamond")
)
two_tone_df <- data.frame(seq_id = "Multi-part", start = c(200, 560), end = c(460, 820), strand = c("+", "-"))
two_tone <- shape_spec(
  "arrow_block",
  head = shape_part(length = 4.5, width = 1.25, fill = "#C84B3B"),
  body = shape_part(fill = "#E8C58E")
)

ggchord(seqs, aes(seq_id = seq_id, length = length)) +
  geom_seq_region(aes(seq_id = seq_id, start = start, end = end), data = regions, thickness = 7, fill = "#E8F2EE", inherit.aes = FALSE) +
  geom_seq(shape = "band", thickness = 1.3) +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand, shape = preset), data = presets, thickness = 4, fill = "#29867A") +
  scale_shape_identity() +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = two_tone_df, shape = two_tone, thickness = 4.5) +
  geom_seq_label(aes(label = seq_id), anchor = "start", hjust = 1) +
  layout_sequences(gap = 18) +
  coord_collinear(fit = "labels")
