When comparing related plasmids, organelle genomes, or sub-genomes, placing them on **concentric circular rings** keeps homologous cassettes radially aligned across clean inter-ring corridors. `coord_circular(rings = "groups")` pairs with `layout_sequences(group_by = seq_groups(...))` and `layout_ring()` to control ring radius, gap, and start angle independently.

## Allocate sequences into concentric rings {#allocate}

Pass `rings = "groups"` to map each group from `seq_groups()` onto its own concentric ring (or `rings = "sequences"` for one sequence per ring). Each `layout_ring()` call sets that ring's relative `radius` and spacing, while `scale_for(..., tracks = "signal", by = "ring")` lets outer and inner quantitative tracks use independent Y domains.

{{example:circular-multi-ring}}

Notice how the inner ring's larger signal values (`10–28`) never flatten the outer ring's smaller signal (`2–7`) because `by = "ring"` trains one Y scale per ring.

## Physical clearance and cross-ring routing {#routing}

Concentric layouts enforce real millimetre clearance: if the requested rings, tracks, and gaps cannot fit in the target figure size, `ggchord` reports the exact millimetre deficit rather than quietly crushing rings together.

When ribbons span three or more rings under `route = "radial"`, `ggchord` checks whether any ribbon crosses an intermediate ring:

- `crossing = "auto"` (default) draws the relationship and emits a concise crossing summary warning.
- `crossing = "error"` halts if any link crosses an intermediate ring.
- `crossing = "allow"` draws crossing ribbons without warning.

## Three-ring series and circle-centre titles {#three-rings}

Restricting ribbons to adjacent corridors (`Inner → Middle` and `Middle → Outer`) keeps every ring free of cross-ring clutter and passes `crossing = "error"` cleanly. Adding `geom_seq_label_circle_center()` anchors a centered summary inside the innermost ring.

{{example:circular-three-rings}}

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md), [Quantitative tracks](tracks.md), and [Scale scope](scale-scope.md).

Continue to the complete real-data lineage (`pUC19 → pBluescript II SK(+) → pcDNA3.1(+)`) in the [three-ring plasmid evolution flagship](case-circular-rings.md), or explore all thirteen real vectors in the [plasmid catalogue](plasmid-catalog.md).
