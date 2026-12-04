library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pSpCas9(BB)-2A-GFP (PX458)"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
# @step check data select(cut_labels, boundary, enzyme_label)
view_ggchord(map, width = 10, height = 8, dpi = 110)
