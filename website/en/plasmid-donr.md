pDONR221 has eleven features on its 4,761 bp circle. Find the rrnB T2 terminator at 268–295 bp. It occupies an interval with two ends. Now follow one outer enzyme label inward: the leader singles out a boundary on the same ruler.

## Keep marks and callouts connected {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-donr:inputs}}

The code gives the cut layer the name "cuts". The next layer uses that name to attach its labels. At boundary 1,418 several records share one callout; their original marks remain in the cut layer. Across this map the 47 records give 42 labelled positions.

{{snippet:plasmid-cuts:cut-layers}}

Follow the outer label back from this row to boundary 1,418. Several names fit on a single callout because the positions coincide.

{{step:map-donr:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds their names and the cut marks. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-donr}}
