library(ggchord)

reference <- data.frame(accver = "pUC19", length = 2686)
primers <- data.frame(accver = "pUC19", start = c(379, 465), end = c(395, 481),
                      strand = c("+", "-"))
cut <- data.frame(accver = "pUC19", pos = 396, cut_top = 396, cut_bottom = 400)
window <- data.frame(instance_id = "M13", accver = "pUC19", start = 370, end = 490)

ggchord(reference) +
  layout_sequences(windows = window) +
  geom_seq() +
  geom_primer(data = primers) +
  geom_restriction_site(data = cut, shape = "cut", size = 5) +
  coord_collinear()
