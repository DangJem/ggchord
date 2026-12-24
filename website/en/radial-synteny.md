`coord_spokes()` projects every reference sequence as a straight ruler radiating outward from a central hub. You keep the linear tick readability of a straight axis while gaining wide angular wedges between sequences — an effective layout when one focal genome connects to several partner lineages.

## Connect one query spoke to two partners {#draw}

Below, three sequences radiate outward from the central hub: **A** (100 bp), **B** (80 bp), and **C** (60 bp). Ribbons fan cleanly into separate angular wedges (`A 20–40` → `B 30–50` and `A 70–75` → `C 10–15`). Follow each backbone arrow outward from the central opening and read every endpoint directly against its linear ticks.

{{example:first-radial}}

## Key geometric controls {#adapt}

Four parameters on `coord_spokes()` adapt the star frame to any number of lineages:

- **`start_angle`**: compass bearing (in degrees) of the first spoke (for example, `45` or `90`).
- **`inner_radius`**: opens the central hub (`0.20`–`0.35`) so sequence origins (`pos = 1`) never crowd together.
- **`curvature`**: gently bends straight spokes when curved wedges read better.
- **`group_gap`**: widens angular gaps between clades defined with `layout_sequences(group_by = seq_groups(...))`.

## Route links past intermediate spokes {#routing}

When a match connects non-adjacent spokes, `geom_link_ribbon(..., avoid = "smooth")` routes the band cleanly around intervening axes while keeping both endpoints exact. Compare the [four-genome spokes flagship](case-radial.md) with the [chord flagship](case-chord.md) to verify that visual route length never distorts biological interval span.

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md) and [Flexible parameters](parameters.md).

Next: tune hub clearance, spoke curvature, grouped sectors, and outer quantitative tracks in [Spoke geometry, grouped sectors and outer tracks](spokes-layout.md).

## Flagship figures {#flagships}

Explore the four-genome spokes flagship with radiating backbones, CDS arrows, smooth non-adjacent ribbons, and external tip labels.

{{flagships:radial-synteny}}
