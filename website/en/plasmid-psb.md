How do you tell a primer from a nearby feature? On this 2,070 bp map, locate the short BioBrick suffix near the start of the ruler. Its interval spans bases 1–21. The two purple primer arrows belong to separate records labelled VR primer and VF2 primer.

## Give the primers their own layer {#layers}

Start with the bundled record for this plasmid. It contains the reference length and separate annotation tables used by the drawing.

{{snippet:map-psb:inputs}}

The primer table already supplies the direction, start and end. The code appends the endpoints to each name, draws an arrow for each row, and binds the purple labels to that layer. Following a purple leader therefore takes you back to a primer, even if another feature covers that interval.

{{snippet:plasmid-primers:primer-layer}}

Use this short table to distinguish the two purple arrows. Match the name and both endpoints before interpreting the direction of each arrow.

{{step:map-psb:check}}

## Complete code and figure {#map}

The complete code starts with the bundled reference, draws the double backbone and its features, then adds feature names and a callout for each distinct cut boundary before adding the primer layer. Run the block in a fresh R session. The final call previews the map at 10 × 8 inches and 110 dpi so the label layout has the same space as the figure below.

{{example:map-psb}}
