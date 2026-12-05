library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
signal <- data.frame(
  accver = "A", start = c(10, 35, 60), end = c(25, 50, 75),
  pos = c(18, 43, 68), value = c(2, 6, 9)
)
point_matches <- data.frame(
  qaccver = "A", qpos = c(18, 43, 68),
  saccver = "B", spos = c(15, 40, 64), pident = c(73, 88, 98)
)

base <- ggchord(reference) + geom_seq() + coord_collinear()

gradient <- base +
  geom_feature(aes(fill = value), data = signal, location = "interval") +
  scale_fill_signal(name = "Signal", limits = c(0, 10), breaks = c(0, 5, 10))
# @step gradient plot gradient

binned <- base +
  geom_track_point(aes(size = value), data = signal, id = "signal") +
  scale_size_binned(name = "Signal", limits = c(0, 10), breaks = c(3, 7),
                    guide = guide_bins(show.limits = TRUE))
# @step binned plot binned

base +
  geom_link_line(aes(colour = pident), data = point_matches, linewidth = 1) +
  scale_colour_link_pident(guide = guide_legend())
