library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pcDNA3.1(+)"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
# @step check data c(observations = nrow(reference$sites), boundaries = nrow(cut_labels))
view_ggchord(map, width = 10, height = 8, dpi = 110)
