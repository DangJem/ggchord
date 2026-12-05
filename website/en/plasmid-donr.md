pDONR221 has eleven features on its 4,761 bp circle. Find the rrnB T2 terminator at 268–295 bp. It occupies an interval with two ends. Now follow one outer enzyme label inward: the leader singles out a boundary on the same ruler.

## Follow a callout to its recorded boundary {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-donr:inputs}}

The label table gives each callout a reference and a cut boundary. At boundary 1,418, several records share one label and one leader to the backbone. Across the map, 47 records give 42 labelled positions.

{{snippet:plasmid-cuts:cut-layers}}

Follow the outer label back from this row to boundary 1,418. Several names fit on a single callout because the positions coincide.

{{step:map-donr:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-donr}}
