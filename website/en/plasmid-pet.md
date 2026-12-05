The T7 terminator covers 26–73 bp on pET-28a(+). Against the full 5,369 bp circle it occupies only a short arc. Look for the coloured body before reading its name. The width of that body records the interval; the width of the lettering depends on the name.

## Give short intervals room for a name {#layers}

Load the selected reference and prepare its feature rows. The span counts both endpoints.

{{snippet:map-pet:inputs}}

The feature layer keeps the recorded colour and shape for all sixteen features. Naming the layer allows the label layer to reuse their final positions. In the complete code below, a name can move to another lane when it cannot fit on its own feature; the feature endpoints stay on the same ruler.

{{snippet:plasmid-features:feature-layer}}

Look up the terminator in the interval table. Locate its two ends on the circle, then follow its name if the label is drawn away from the feature.

{{step:map-pet:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-pet}}
