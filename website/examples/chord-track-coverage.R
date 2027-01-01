library(ggchord)
library(ggplot2)

ref <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
reads <- data.frame(
  seq_id = c("A", "A", "A", "A", "B", "B"),
  start = c(10, 18, 45, 70, 15, 50),
  end = c(35, 42, 68, 92, 40, 75)
)

ggchord(ref, aes(seq_id = seq_id, length = length)) +
  layout_sequences(gap = 18) +
  geom_seq_arrow(aes(colour = seq_id), linewidth = 1.2) +
  layout_track("cov", side = "positive", thickness = 11, gap = 3) +
  stat_coverage(
    aes(seq_id = seq_id, start = start, end = end, y = after_stat(mean_depth)),
    data = reads, track = "cov", binwidth = 20,
    fill = "#C96A42", alpha = 0.8
  ) +
  scale_for(scale_y_continuous("Depth"), tracks = "cov") +
  geom_seq_label(aes(label = seq_id), label_layout = label_layout_fixed(side = "negative", offset = 6)) +
  scale_colour_sequence(guide = "none") +
  coord_chord(fit = "labels", clip = "off")
