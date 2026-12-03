library(ggchord)
source(system.file("examples", "plasmid-map.R", package = "ggchord", mustWork = TRUE),
  local = TRUE)

reference <- flagship_circular_example$references[["pTRIPZ"]]
outside_features <- reference$features |>
  dplyr::filter(label == "tet operator") |>
  dplyr::pull(feature_id)
draw_plasmid_map(reference$seq_data, reference$features, reference$sites, reference$primers,
  outside_features = outside_features)
