library(ggchord)

reference <- data.frame(accver = "R", length = 100)
features <- data.frame(accver = "R", start = c(20, 60), end = c(35, 75))
window <- data.frame(instance_id = "detail", accver = "R", start = 15, end = 40)

overview <- ggchord(reference) +
  geom_seq() +
  geom_feature(data = features) +
  coord_circular()

detail <- ggchord(reference) +
  geom_seq() +
  geom_site(data = data.frame(accver = "R", pos = 25), shape = "point") +
  layout_sequences(windows = window) +
  coord_collinear()

# @step detail plot detail
fusion_magnify_manual(overview, detail, window)
