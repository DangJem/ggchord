# From the repository root, load the same recipe supplied with the package.
source("inst/examples/plasmid-map.R", local = TRUE)

# Catalogue records also carry provenance and source observations.
draw_reference_map <- function(reference, overview = FALSE, outside_features = character(),
                               feature_linewidth = 0.40) {
  draw_plasmid_map(reference$seq_data, reference$features, reference$sites,
    reference$primers, overview = overview, outside_features = outside_features,
    feature_linewidth = feature_linewidth)
}

# The wide 144 dpi figure includes the full set of enzyme aliases.
draw_readme_plasmid <- function() {
  draw_reference_map(flagship_circular_example$dense, feature_linewidth = 0.18)
}

# Produce the thirteen named catalogue maps using the same complete records
# and the pTRIPZ label placement used in the handbook.
draw_plasmid_catalogue <- function() {
  lapply(flagship_circular_example$references, function(reference) {
    outside_features <- if (reference$seq_data$accver[[1L]] == "pTRIPZ") {
      reference$features$feature_id[reference$features$label %in% "tet operator"]
    } else character()
    draw_reference_map(reference, outside_features = outside_features)
  })
}
