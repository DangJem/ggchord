Beyond single-molecule plasmid maps, `coord_circular()` supports **concentric multi-ring layouts**. Grouping sequences onto separate rings lets you compare related genomes, plasmids, or sub-genomes side by side while preserving per-ring quantitative tracks and drawing cross-ring homology ribbons cleanly across the space between rings.

## Allocate sequences into concentric rings {#allocate}

Pass `rings = "groups"` (paired with `layout_sequences(group_by = seq_groups(...))`) to place each sequence group on its own ring, or `rings = "sequences"` to give every sequence a dedicated concentric ring. Use `layout_ring()` to set each ring's relative `radius`, inter-ring `gap` (in mm), or angular `align` / `anchor`.

{{example:circular-multi-ring}}

In this example:

1. `seq_groups(by = "ring_group", order = c("Outer", "Inner"))` places `A1` and `A2` on the outer ring (`radius = 1.0`) and `B1` and `B2` on the inner ring (`radius = 0.56`).
2. `scale_for(scale_y_continuous("Signal"), tracks = "signal", by = "ring")` gives each ring its own quantitative Y domain so a low-amplitude outer track (`2–7`) is not flattened by a higher-amplitude inner track (`10–28`).
3. `geom_link_ribbon(..., route = "radial", crossing = "allow")` routes cross-ring connections directly between the outer and inner rings.

## Physical clearance and cross-ring routing {#routing}

Multi-ring layouts enforce physical clearance in millimetres: if two rings plus their features, tracks, and gaps cannot fit at the target canvas size, `ggchord` reports the exact millimetre shortage rather than silently overlapping rings.

When links span three or more rings, `route = "radial"` inspects the full ribbon contour (including band width) for intermediate ring crossings:

- `crossing = "auto"` (default) keeps the scientific relationship and emits a summary warning when a ribbon crosses an intermediate ring;
- `crossing = "error"` stops if any intermediate ring would be crossed;
- `crossing = "allow"` draws the crossing ribbon without warning.

## Three-ring series and circle-centre titles {#three-rings}

Connecting only strictly adjacent tiers — for example, `pUC19` (inner ring) to `pBR322` (middle ring) and `pBR322` to `pETDuet-1` (outer ring) — keeps every ribbon inside its own inter-ring corridor with zero intermediate-ring crossings. Adding `geom_seq_label_circle_center()` places a crisp centered title inside the innermost ring so the circular composition stays balanced.

{{example:circular-three-rings}}

> **Further reading in Data and operations:** Learn more about `seq_groups()` in [Sequence layout, windows and groups](multi-sequence-layout.md), and per-ring track scaling in [Quantitative tracks](tracks.md) and [Scale scope](scale-scope.md).

See the complete six-plasmid real-data composition in the [three-ring plasmid lineage flagship](case-circular-rings.md), or continue to [reading dense plasmid maps](circular-density.md).
