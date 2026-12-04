library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pTRIPZ"]]
features <- reference$features |>
  mutate(span = end - start + 1)
features <- features |>
  mutate(outer_label = if_else(label == "tet operator", label, NA_character_),
    label = if_else(is.na(outer_label), label, NA_character_))

# @section draw
source("plasmid/features.R")
source("plasmid/outside.R")
source("plasmid/cuts.R")
view_ggchord(map, width = 10, height = 8, dpi = 110)
