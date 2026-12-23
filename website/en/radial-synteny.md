`coord_spokes()` projects each sequence onto a straight ruler radiating outward from a central hub. This layout combines the straight-line readability of a ruler with an open central and inter-spoke space for homology ribbons — especially helpful when one focal genome connects to several partner genomes.

## Trace a ribbon between two spokes {#draw}

Start with two sequences and one interval match. Follow the direction arrows outward from each spoke's origin: the ribbon joins 20–40 bp on A to 30–50 bp on B.

{{example:views-radial}}

Read each spoke against its own labelled ticks. The open wedge between spokes gives connecting bands room to curve without overlapping adjacent sequence backbones.

## Give the query a second subject {#adapt}

Add C (60 bp) and a second match linking A (70–75 bp) to C (10–15 bp). Two bands now radiate from A to separate partner spokes. Use `start_angle` to rotate the hub, `inner_radius` to widen or tighten the central opening, `curvature` to bend individual spokes, and `group_gap` with `seq_groups()` to separate sequence clades.

{{example:first-radial}}

## Read a relation that crosses intermediate spokes {#routing}

In the [four-genome spokes case](case-radial.md), a longer connecting route arcs cleanly past intermediate spokes while keeping both endpoints exact. Compare the same dataset in the [chord case](case-chord.md) to see how visual path length never alters source interval length.

> **Further reading in Data and operations:** See [Sequence layout, windows and groups](multi-sequence-layout.md) for ordering, flipping, and grouping spokes, and [Flexible parameters](parameters.md) for setting per-sequence `curvature` or `radius` by named vector.

Continue to [Sankey two-column plots](sankey.md).

## Flagship figures {#flagships}

Inspect the four-genome spokes flagship combining radiating backbones, CDS arrows, nonadjacent ribbons, and external labels.

{{flagships:radial-synteny}}
