# The thirteen reference maps use the same complete inputs as the catalogue.
# See website/handbook-examples.json for the registered export dimensions:
# pETDuet-1 uses 11 x 9 inches; the other maps use 10 x 8 inches, at 110 dpi.
library(ggchord)
library(ggplot2)
library(dplyr)
source("examples/flagship-circular.R")

plasmid_maps <- lapply(flagship_circular_example$references, function(reference) {
  outside_features <- if (reference$seq_data$accver[[1L]] == "pTRIPZ") {
    reference$features |>
      filter(label == "tet operator") |>
      pull(feature_id)
  } else character()
  draw_reference_map(reference, outside_features = outside_features)
})

# Choose a named map and use ordinary ggsave() with its registered dimensions.
plasmid_maps[["pET-28a(+)"]]
