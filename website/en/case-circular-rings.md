Three real laboratory plasmids from `flagship_circular_example` trace one direct engineering lineage across three concentric rings: the minimal *E. coli* cloning backbone `pUC19` (inner ring, 2.7 kb), the phagemid vector `pBluescript II SK(+)` (middle ring, 3.0 kb), and the mammalian expression vector `pcDNA3.1(+)` (outer ring, 5.4 kb).

## Aligning three plasmids across concentric corridors {#inputs}

Placing one complete circular molecule per ring keeps every inter-ring corridor legible. `layout_sequences(group_by = seq_groups(...))` assigns the three rings from outside to inside, and each `layout_ring()` opens an aligned 12 o'clock header gap (`start_angle = -angular_gap / 2`) so the three ring names stack cleanly without touching any backbone or ribbon.

Exact 19-mer runs from `find_kmer_matches()` identify six conserved functional cassettes across adjacent rings: `lacZα`, `ori`, and `AmpR` carry forward in direct orientation from `pUC19` through `pBluescript II SK(+)` into `pcDNA3.1(+)`, while `f1 ori` undergoes a clean 429 bp inversion between `pBluescript II SK(+)` and `pcDNA3.1(+)`.

{{step:case-circular-rings:source}}

## Complete code and figure {#complete}

To keep the corridors calm and free of visual collisions:

- Unstroked low-saturation ribbons stay in the background while `position_offset_ends()` leaves a crisp breathing gap between each ribbon and the backbone arrows.
- `pBluescript II SK(+)` places `lacZα` on the inner face (opposite `pUC19`) and `f1 ori` on the outer face (opposite `pcDNA3.1(+)`), eliminating overlap in the right corridor.
- A 300 bp sliding-window GC% track (`layout_track(..., rings = "Outer")`) and repelled horizontal elbow labels sit solely around the outer perimeter, leaving the interior corridors uncluttered.

{{example:case-circular-rings}}

> **Related topics:** [Multi-ring circular maps](circular-rings.md) covers `layout_ring()` and crossing diagnostics; [Scale scope](scale-scope.md) explains scoped fill legends and track axes.
