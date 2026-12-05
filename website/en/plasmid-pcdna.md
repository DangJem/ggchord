Read the CMV enhancer on pcDNA3.1(+) as an interval from 235 to 614 bp. Then find the outer callout at 180. Both annotations use the same 5,428 bp ruler, but the callout locates a single boundary and the enhancer occupies a length of DNA.

## Count observations and labelled positions {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-pcdna:inputs}}

The table of cuts contains 51 selected observations. Here the code chooses a boundary for each observation and groups observations with the same reference and boundary. When you count the labels on the perimeter, the result is 47 distinct positions.

{{snippet:plasmid-cuts:site-labels}}

Compare the two counts. Count the original rows for the number of observations, then count the grouped rows for the number of outer labels.

{{step:map-pcdna:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-pcdna}}
