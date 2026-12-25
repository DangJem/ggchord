library(ggchord)
library(ggplot2)

reference <- data.frame(seq_id = "R", length = 99)
windows <- data.frame(seq_id = "R", midpoint = c(17, 50, 83), span = 33,
                      value = c(2, 6, 4))

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_track_col(aes(seq_id = seq_id, pos = midpoint, y = value, width = span), data = windows) +
  layout_track(thickness = 15) +
  scale_y_continuous(name = "Signal (a.u.)", limits = c(0, 8)) +
  coord_collinear()
