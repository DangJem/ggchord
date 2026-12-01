# From the repository root, load the same recipe supplied with the package.
source("inst/examples/plasmid-map.R", local = TRUE)

# Catalogue records also carry provenance and source observations.
draw_reference_map <- function(reference, overview = FALSE, outside_features = character(),
                               feature_linewidth = 0.18) {
  draw_plasmid_map(reference$seq_data, reference$features, reference$sites,
    reference$primers, overview = overview, outside_features = outside_features,
    feature_linewidth = feature_linewidth)
}

reference <- flagship_circular_example$references[["pUC19"]]
draw_reference_map(reference)
