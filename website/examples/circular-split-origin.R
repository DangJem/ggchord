library(ggchord)

reference <- data.frame(seq_id = "pETDuet-1", length = 5420)
promoter <- data.frame(seq_id = "pETDuet-1", start = 1, end = 5420, strand = "+")
promoter$segments <- list(data.frame(start = c(5404, 1), end = c(5420, 2)))

# @step pieces data promoter$segments[[1]]

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  geom_seq() +
  geom_feature(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = promoter) +
  scale_seq_continuous(breaks = c(1, 1000, 2000, 3000, 4000, 5000)) +
  coord_circular()
