library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pEarleyGate 201"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @step check data filter(features, label == "LB T-DNA repeat") |> select(label, start, end, span)
# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
view_ggchord(map, width = 10, height = 8, dpi = 110)
