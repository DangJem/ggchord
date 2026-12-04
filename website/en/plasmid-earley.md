On the 11,779 bp pEarleyGate 201 circle the LB T-DNA repeat spans just 1–25 bp. Find its name, follow the leader if there is one, then compare the body with its neighbours. A long name may mark a very short stretch of the ruler.

## Separate text placement from feature size {#layers}

The features keep their recorded endpoints when the layout sends their labels to an adjacent lane. In the code, the feature layer receives an ID so later label calls can find the bodies already placed on the circle. The 37 outer cut labels point to boundaries on the same ruler.

{{snippet:plasmid-features:feature-layer}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds their names and the cut marks. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-earley}}
