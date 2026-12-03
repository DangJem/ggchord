library(ggchord)
library(ggplot2)
library(dplyr)

record <- flagship_circular_example$references[["pUC19"]]
features <- record$features |>
  filter(type %in% c("CDS", "primer_bind", "misc_feature"))

ggchord(record$seq_data) +
  geom_seq() +
  geom_feature(
    aes(fill = type), data = features,
    position = position_feature_avoid_overlap(side = "negative")
  ) +
  scale_fill_manual(
    name = "Feature", values = c(CDS = "#2B7580", primer_bind = "#C5753B",
                                 misc_feature = "#81729A")
  ) +
  coord_circular()
