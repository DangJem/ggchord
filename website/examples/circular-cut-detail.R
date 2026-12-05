library(ggchord)

reference <- data.frame(accver = "pUC19", length = 2686)
region <- data.frame(accver = "pUC19", start = 396, end = 401)
cut <- data.frame(accver = "pUC19", pos = 396, cut_top = 396, cut_bottom = 400)
window <- data.frame(instance_id = "eco", accver = "pUC19", start = 394, end = 403)

ggchord(reference) +
  layout_sequences(windows = window) +
  geom_seq_region(data = region) +
  geom_seq() +
  geom_site(data = cut[c("accver", "pos")], shape = "point") +
  geom_restriction_site(data = cut, shape = "cut", size = 5) +
  scale_seq_continuous(breaks = 394:403) +
  coord_collinear()
