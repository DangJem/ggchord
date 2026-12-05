On pBR322, six feature intervals share a 4,361 bp ruler. Find the TcR arrow and read its two ends against the ruler. It spans bases 86–1,276 on the positive strand. The arrow shows direction while its angular width shows how much of the circle this interval occupies.

## Read one label for a shared cut {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-pbr:inputs}}

Now look outside the circle at boundary 1,357. Multiple selected cuts coincide there. The code groups their names for display and keeps the IDs of the original records in the label table. This explains why 47 records produce only 42 labelled positions.

{{snippet:plasmid-cuts:site-labels}}

Inspect the displayed name at 1,357 and match it to the outer label. The names on that line share one boundary.

{{step:map-pbr:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-pbr}}
