pETDuet-1 puts twenty interval features and five separately recorded primer annotations on the same circle. Try finding the lac operator near the start, at 3–27 bp, then following one purple primer label to its arrow. The two ATG annotations are each only 3 bp long. Their tiny arrows show the recorded spans. The purple primer arrows come from a separate layer.

## Let nearby primer labels show their intervals {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-duet:inputs}}

Two primer records are called T7 Terminator Primer. The coordinate range appended to the name lets you tell them apart. Here each label points back to its own arrow. The enzyme labels around the same margin report 54 distinct boundaries from 58 selected cuts.

{{snippet:plasmid-primers:primer-layer}}

The same name appears twice. Compare the two intervals, then find the two separately placed primer arrows using their printed endpoints.

{{step:map-duet:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary before adding the primer layer. Run the block in a fresh R session. The final call previews the map at 11 × 9 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-duet}}
