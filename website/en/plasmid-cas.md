This 9,288 bp reference has nineteen interval features and only four selected cut observations. Find the U6 promoter at 1–249 bp, then look around the perimeter. Most of the names you see belong to features; only four callouts represent cut positions.

## Read a sparse ring of cut labels {#layers}

Each selected cut occurs at a different boundary, so each gets its own label. Compare this with [pETDuet-1](plasmid-duet.md), where several observations share a boundary. The two maps use the same cut and label layers; their different densities come from the records selected for each figure.

{{snippet:plasmid-cuts:cut-layers}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds their names and the cut marks. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-cas}}
