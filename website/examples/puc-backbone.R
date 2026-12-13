library(ggchord)

reference <- data.frame(seq_id = "R", length = 100)

ggchord(reference) +
  geom_seq() +
  scale_seq_continuous(breaks = c(1, 25, 50, 75)) +
  coord_circular()
