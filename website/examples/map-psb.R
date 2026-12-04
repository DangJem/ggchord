library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pSB1C3"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
source("plasmid/primers.R")
# @step check data select(primers, name, start, end, strand)
view_ggchord(map, width = 10, height = 8, dpi = 110)
