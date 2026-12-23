library(ggchord)

reference <- data.frame(seq_id = "pUC19", length = 2686)
primers <- data.frame(seq_id = "pUC19", start = c(379, 465), end = c(395, 481),
                      strand = c("+", "-"))
cut <- data.frame(seq_id = "pUC19", pos = 396, cut_top = 396, cut_bottom = 400)
window <- data.frame(instance_id = "M13", seq_id = "pUC19", start = 370, end = 490)

ggchord(reference, aes(seq_id = seq_id, length = length)) +
  layout_sequences(windows = window) +
  geom_seq() +
  geom_primer(aes(seq_id = seq_id, start = start, end = end, strand = strand), data = primers) +
  geom_cuts(aes(seq_id = seq_id, boundary = cut_top, boundary2 = cut_bottom), data = cut, shape = "tick", size = 5) +
  coord_collinear()
