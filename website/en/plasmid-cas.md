This 9,288 bp reference has nineteen interval features and only four selected cut observations. Find the U6 promoter at 1–249 bp, then look around the perimeter. Most of the names you see belong to features; only four callouts represent cut positions.

## Read a sparse ring of cut labels {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-cas:inputs}}

Each selected cut occurs at a different boundary, so each gets its own label. Compare this with [pETDuet-1](plasmid-duet.md), where several observations share a boundary. Both maps label each distinct boundary once. The number of distinct boundaries determines how crowded the outside labels are.

{{snippet:plasmid-cuts:cut-layers}}

Use these four rows as a reading key for the outer callouts. Read the boundary in each row, then locate the corresponding label on the full circle.

{{step:map-cas:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-cas}}
