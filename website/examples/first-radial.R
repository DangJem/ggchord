library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B", "C"), length = c(100, 80, 60))
hits <- data.frame(
  qaccver = "A", qstart = c(20, 70), qend = c(40, 75),
  saccver = c("B", "C"), sstart = c(30, 10), send = c(50, 15)
)

ggchord(reference) +
  geom_seq_arrow(aes(colour = accver)) +
  geom_link_ribbon(data = hits) +
  coord_radial_synteny(start_angle = 90, fit = "labels")
