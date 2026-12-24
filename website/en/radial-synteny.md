`coord_spokes()` projects every reference sequence as a straight ruler radiating outward from a central hub. You keep the linear tick readability of a straight axis while gaining wide angular wedges between sequences — an effective layout when one focal genome connects to several partner lineages.

## Trace a ribbon between two spokes {#draw}

Start with sequences A (100 bp) and B (80 bp) linked by one match (A `20–40` → B `30–50`). Follow the backbone arrows outward from the central opening and read each endpoint directly against its ticks.

{{example:views-radial}}

## Connect one query spoke to two partners {#adapt}

Adding sequence C (60 bp) and a second match from A (`70–75`) to C (`10–15`) fans ribbons cleanly into separate wedges. Tune `start_angle` to orient your focal sequence, `inner_radius` to open the hub, `curvature` to bend spokes gently, and `group_gap` with `seq_groups()` to cluster clades.

{{example:first-radial}}

## Route links past intermediate spokes {#routing}

When a match connects non-adjacent spokes, `geom_link_ribbon(..., avoid = "smooth")` routes the band cleanly around intervening axes while keeping both endpoints exact. Compare the [four-genome spokes flagship](case-radial.md) with the [chord flagship](case-chord.md) to verify that visual route length never distorts biological interval span.

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md) and [Flexible parameters](parameters.md).

Next: [Spoke geometry, grouped sectors and outer tracks](spokes-layout.md).

## Flagship figures {#flagships}

Explore the four-genome spokes flagship with radiating backbones, CDS arrows, smooth non-adjacent ribbons, and external tip labels.

{{flagships:radial-synteny}}
