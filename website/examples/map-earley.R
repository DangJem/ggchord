library(ggchord)
source(system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE),
  local = TRUE)

reference <- flagship_circular_example$references[["pEarleyGate 201"]]
draw_plasmid_map(reference$seq_data, reference$features, reference$sites, reference$primers)
