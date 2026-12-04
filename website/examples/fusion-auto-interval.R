library(ggchord)

reference <- data.frame(accver = "R", length = 100)
features <- data.frame(accver = "R", start = c(20, 60), end = c(35, 75))
window <- data.frame(accver = "R", start = 15, end = 40)

overview <- ggchord(reference) +
  geom_seq() +
  geom_feature(data = features) +
  coord_circular()

# @step overview plot overview
fusion_magnify_auto(overview, window, level = "feature")
