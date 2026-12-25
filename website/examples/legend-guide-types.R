library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = c("A", "B"), length = c(100, 80))
signal <- data.frame(
  seq_id = "A", start = c(10, 35, 60), end = c(25, 50, 75),
  pos = c(18, 43, 68), value = c(2, 6, 9)
)
point_matches <- data.frame(
  seq_id = "A", pos = c(18, 43, 68),
  seq_id2 = "B", pos2 = c(15, 40, 64), identity_pct = c(73, 88, 98)
)

base <- ggchord(reference, aes(seq_id = seq_id, length = length)) + geom_seq() + coord_collinear()

gradient <- base +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, fill = value), data = signal, geom = "interval") +
  scale_fill_signal(name = "Signal", limits = c(0, 10), breaks = c(0, 5, 10))
# @step gradient plot gradient

binned <- base +
  geom_track_point(aes(seq_id = seq_id, pos = pos, y = value, size = value), data = signal, id = "signal") +
  scale_size_binned(name = "Signal", limits = c(0, 10), breaks = c(3, 7),
                    guide = guide_bins(show.limits = TRUE))
# @step binned plot binned

base +
  geom_link_line(
    aes(seq_id = seq_id, pos = pos, seq_id2 = seq_id2, pos2 = pos2, colour = identity_pct),
    data = point_matches, linewidth = 1
  ) +
  scale_colour_identity_pct(guide = guide_legend())
