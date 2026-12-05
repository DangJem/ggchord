The f1 ori feature on pBluescript II SK(+) extends from 3 to 458 bp on the reverse strand. Locate it just after the start of the 2,961 bp ruler. Read its extent along the circle before looking at the labels that sit beyond its edge.

## Follow the leader back to the ruler {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-blue:inputs}}

An enzyme name may have been shifted sideways to leave room for its neighbours. Its leader still ends at the recorded boundary. For example, the outer annotation at 227 combines coincident records. The label layer takes its anchor straight from the cut coordinates in its own table.

{{snippet:plasmid-cuts:cut-layers}}

Look up boundary 227, then follow the matching outer label back to the backbone. All names in this row share that one position.

{{step:map-blue:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-blue}}
