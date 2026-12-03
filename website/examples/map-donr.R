library(ggchord)
source(system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE),
  local = TRUE)

reference <- flagship_circular_example$references[["pDONR221"]]
draw_plasmid_map(reference$seq_data, reference$features, reference$sites, reference$primers)
