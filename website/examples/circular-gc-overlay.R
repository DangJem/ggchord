library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = "R", length = 99)
windows <- data.frame(seq_id = "R", midpoint = c(17, 50, 83), span = 33,
                      value = c(2, 6, 4))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  add_track(
    geom_track_col(aes(seq_id = seq_id, pos = midpoint, y = value, width = span), data = windows),
    geom_track_line(aes(seq_id = seq_id, pos = midpoint, y = value), data = windows),
    thickness = 12
  ) +
  scale_y_continuous(name = "Signal (a.u.)", limits = c(0, 8)) +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
