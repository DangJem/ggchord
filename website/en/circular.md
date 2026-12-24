Plasmids, bacterial chromosomes, and organelle genomes have no physical ends: base `L` bonds directly back to base `1`. `coord_circular()` closes a single reference into a continuous 360° circle (or stacks multiple references onto concentric rings) while preserving exact `1..L` coordinates and wrapping features smoothly across the origin.

## Draw and orient the backbone {#draw}

Register the molecule's name and total length in the reference table (adding `topology = "circular"` via `as_ggchord_seq(..., topology = "circular")` records circularity explicitly for readers and validators, while `coord_circular()` also closes a plain two-column table cleanly). By default, `coord_circular()` places base `1` at 12 o'clock and runs ticks clockwise around the ring.

{{example:puc-backbone}}

## Stack overlapping features without altering coordinates {#adapt}

Add two overlapping genes on R: a plus-strand arrow from 12–40 bp and a minus-strand arrow from 32–55 bp. `position_lanes()` packs them into distinct concentric lanes inside the ring so bases 32–40 remain aligned radially on both features.

{{example:first-circular}}

Because lane packing adjusts only radial offset in millimetres, both arrows still begin and end at their exact recorded base positions.

## Single-ring controls for plasmid maps {#single-ring-controls}

Four lightweight controls turn a basic ring into a clean plasmid diagram:

| Control | Purpose |
| --- | --- |
| `coord_circular(start_angle = 90, radius = 0.85, fit = "labels")` | Rotate base `1`, shrink the ring slightly to leave outer callout room, and expand margins for labels |
| `geom_seq(shape = "double", thickness = 1.4)` | Draw classic double-stranded plasmid rails instead of a single line |
| `geom_seq_label_circle_center(aes(label = ...))` | Place molecule name and length cleanly centred inside the ring |
| `theme_ggchord_plasmid()` | Clean white canvas tuned for circular plasmid maps |

Next: handle features that wrap across base 1 and customize feature shapes in [Features and origin-spanning intervals](circular-intervals.md).

> **Related topics in Data and operations:** [Feature shapes with `shape_spec()`](feature-shapes.md), [Positions and labels](annotations.md), and [Quantitative tracks](tracks.md).

## Flagship figures {#flagships}

Explore both modes of `coord_circular()`: the high-density single-ring [pETDuet-1 plasmid map](plasmid-duet.md), the introductory [pUC19 map](case-circular.md), and the concentric [three-ring plasmid evolution flagship](case-circular-rings.md).

{{flagships:circular}}
