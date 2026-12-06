library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pBluescript II SK(+)"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
# @step check data filter(cut_labels, boundary == 227) |> select(boundary, enzyme_label)
view_ggchord(map, width = 12, height = 10, dpi = 110)
