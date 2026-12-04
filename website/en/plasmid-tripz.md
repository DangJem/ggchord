With 33 features on a 13,320 bp circle, a name can be harder to place than its feature. Find the bold tet operator label outside pTRIPZ and follow its line inward. The feature still occupies its recorded interval on the inner track.

## Move one name outside the circle {#layers}

The data step assigns the tet operator name to a separate label column and leaves its ordinary label empty. The extra label layer below reads that column. Because it anchors to the placed features, the leader stays attached to the same interval when the text moves.

{{snippet:plasmid-outside:outside-label}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds their names and the cut marks. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-tripz}}
