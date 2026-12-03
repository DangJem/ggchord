library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "R", length = 99)
windows <- data.frame(accver = "R", midpoint = c(17, 50, 83), span = 33,
                      value = c(2, 6, 4))

ggchord(reference) +
  geom_seq() +
  add_track(
    geom_track_col(aes(x = midpoint, y = value, width = span), data = windows),
    geom_track_line(aes(x = midpoint, y = value), data = windows),
    thickness = 12
  ) +
  scale_y_continuous(name = "Signal (a.u.)", limits = c(0, 8)) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
