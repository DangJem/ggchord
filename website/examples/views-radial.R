library(ggchord)
library(ggplot2)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

ggchord(reference) +
  geom_seq_arrow(aes(colour = accver)) +
  geom_link_ribbon(data = hit) +
  coord_radial_synteny(start_angle = 90, fit = "labels")
