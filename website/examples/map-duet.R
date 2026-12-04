library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pETDuet-1"]]
features <- reference$features |>
  mutate(span = vapply(segments, function(s) sum(s$length_bp), numeric(1)))

# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
source("plasmid/primers.R")
view_ggchord(map, width = 11, height = 9, dpi = 110)
