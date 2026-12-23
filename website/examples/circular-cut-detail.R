library(ggchord)

reference <- data.frame(seq_id = "pUC19", length = 2686)
region <- data.frame(seq_id = "pUC19", start = 396, end = 401)
cut <- data.frame(seq_id = "pUC19", pos = 396, cut_top = 396, cut_bottom = 400)
window <- data.frame(instance_id = "eco", seq_id = "pUC19", start = 394, end = 403)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = window) +
  geom_seq_region(aes(seq_id = seq_id, start = start, end = end), data = region) +
  geom_seq() +
  geom_site(aes(seq_id = seq_id, pos = pos), data = cut[c("seq_id", "pos")], shape = "circle") +
  geom_cuts(aes(seq_id = seq_id, boundary = cut_top, boundary2 = cut_bottom), data = cut, shape = "tick", size = 5) +
  scale_seq_continuous(breaks = 394:403) +
  coord_collinear()
