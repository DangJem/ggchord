At first glance, the rings on pTRE-Tight-BI can make nearby annotations look unrelated. Use the 2,856 bp ruler as a guide. One tet operator occupies 12–30 bp. The bidirectional TRE promoter has multiple recorded pieces, which the plot keeps together as one feature.

## Decide which feature is placed first {#layers}

Load the selected reference and prepare its feature rows. The span counts both endpoints.

{{snippet:map-tre:inputs}}

When intervals overlap, placing one near the backbone may move another to the next track. The expression below adds up the lengths of the pieces of each feature. The feature layer then uses this total as its placement priority and marks boundaries between segments.

{{snippet:map-tre:inputs}}

Inspect the segment count for the promoter. A single feature name can remain attached even when its recorded pieces cover distinct stretches of the circle.

{{step:map-tre:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds their names and the cut marks. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-tre}}
