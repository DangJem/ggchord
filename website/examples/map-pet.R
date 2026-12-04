library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pET-28a(+)"]]
features <- reference$features |>
  mutate(span = end - start + 1)

# @step check data filter(features, label == "T7 terminator") |> select(label, start, end, strand)
# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
view_ggchord(map, width = 10, height = 8, dpi = 110)
