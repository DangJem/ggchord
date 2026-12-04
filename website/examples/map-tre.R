library(ggchord)
library(ggplot2)
library(dplyr)

# @section inputs
reference <- flagship_circular_example$references[["pTRE-Tight-BI"]]
features <- reference$features |>
  mutate(span = vapply(segments, function(s) sum(s$length_bp), numeric(1)))

# @step check data filter(features, label == "bidirectional TRE promoter") |> transmute(label, pieces = vapply(segments, nrow, integer(1)), span)
# @section draw
source("plasmid/features.R")
source("plasmid/cuts.R")
view_ggchord(map, width = 10, height = 8, dpi = 110)
