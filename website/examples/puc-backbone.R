library(ggchord)

reference <- data.frame(accver = "R", length = 100)

ggchord(reference) +
  geom_seq() +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
