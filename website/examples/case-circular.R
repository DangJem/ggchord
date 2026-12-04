library(ggchord)
source(system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE),
  local = TRUE)

# @section inputs
reference <- flagship_circular_example$references[["pUC19"]]
# @section draw
draw_plasmid_map(reference$seq_data, reference$features, reference$sites, reference$primers)
