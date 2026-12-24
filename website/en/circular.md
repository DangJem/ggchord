Plasmids, bacterial chromosomes, and organelle genomes have no physical ends: base `L` bonds directly back to base `1`. `coord_circular()` closes a single reference into a continuous 360° circle (or stacks multiple references onto concentric rings) while preserving exact `1..L` coordinates and wrapping features smoothly across the origin.

## Draw and orient the backbone {#draw}

Register the molecule's name and total length in the reference table. By default, `coord_circular()` places base `1` at 12 o'clock and runs ticks clockwise around the ring.

{{example:puc-backbone}}

## Stack overlapping features without altering coordinates {#adapt}

Add two overlapping genes on R: a plus-strand arrow from 12–40 bp and a minus-strand arrow from 32–55 bp. `position_lanes()` packs them into distinct concentric lanes inside the ring so bases 32–40 remain aligned radially on both features.

{{example:first-circular}}

Because lane packing adjusts only radial offset in millimetres, both arrows still begin and end at their exact recorded base positions.

Next, handle [features that wrap across the origin](circular-intervals.md), plot [primers and restriction cuts](circular-cuts.md), tune [dense plasmid callouts](circular-density.md), or compare molecules on [concentric multi-ring maps](circular-rings.md).

> **Related topics in Data and operations:** [Feature shapes with `shape_spec()`](feature-shapes.md), [Positions and labels](annotations.md), and [Quantitative tracks](tracks.md).

## Flagship figures {#flagships}

Explore both modes of `coord_circular()`: the high-density single-ring [pETDuet-1 plasmid map](plasmid-duet.md), the introductory [pUC19 map](case-circular.md), and the concentric [three-ring plasmid evolution flagship](case-circular-rings.md).

{{flagships:circular}}
