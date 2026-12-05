With 33 features on a 13,320 bp circle, a name can be harder to place than its feature. Find the bold tet operator label outside pTRIPZ and follow its line inward. Each tet operator is a 19 bp block on the inner track. Its short arc follows the recorded interval even when the label sits outside the circle.

## Move one name outside the circle {#layers}

Load the selected reference and prepare its feature rows. The span counts both endpoints.

{{snippet:map-tripz:inputs}}

The data step assigns the tet operator name to a separate label column and leaves its ordinary label empty. The extra label layer below reads that column. Because it anchors to the placed features, the leader stays attached to the same interval when the text moves.

{{snippet:plasmid-outside:outside-label}}

Find the rows routed to the separate label layer. The ordinary name is empty only for these rows. Their endpoints still locate the features on the original circle.

{{step:map-tripz:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-tripz}}
