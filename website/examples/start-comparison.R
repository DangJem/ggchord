library(ggchord)

reference <- data.frame(accver = c("A", "B"), length = c(100, 80))
hit <- data.frame(qaccver = "A", qstart = 20, qend = 40, saccver = "B", sstart = 30, send = 50)

comparison <- ggchord(reference) +
  geom_seq() +
  geom_link_ribbon(data = hit) +
  geom_seq_label(label_layout = layout_label_fixed(side = "negative", offset = 8)) +
  coord_chord()
comparison
