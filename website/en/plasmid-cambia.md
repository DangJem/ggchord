In the pCAMBIA1300 source, M13 fwd is a feature at 60–76 bp on the reverse strand. This map has seventeen feature records and no entries in the separate primer table. The name itself does not determine which table supplied the annotation.

## Read multipart features as one annotation {#layers}

Load the selected reference and prepare its feature rows. The span counts both endpoints.

{{snippet:map-cambia:inputs}}

The lacZα and MCS entries each have more than one recorded piece. The feature layer draws the supplied shape and colour and keeps the segment boundaries visible. Their names can then stay attached to the whole feature even where its parts occupy separate spans.

{{snippet:plasmid-features:feature-layer}}

Inspect the two multipart entries. Each row has one name and more than one recorded piece. Look for the boundaries within each feature in the final map.

{{step:map-cambia:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-cambia}}
