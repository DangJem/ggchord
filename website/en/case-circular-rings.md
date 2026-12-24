Three real laboratory plasmids from `flagship_circular_example` trace one direct engineering lineage across three concentric rings: the minimal *E. coli* cloning backbone `pUC19` (inner ring, 2.7 kb), the phagemid vector `pBluescript II SK(+)` (middle ring, 3.0 kb), and the mammalian expression vector `pcDNA3.1(+)` (outer ring, 5.4 kb).

## Aligning three plasmids across concentric corridors {#inputs}

Placing one complete circular molecule per ring keeps every inter-ring corridor legible. Exact 19-mer runs from `find_kmer_matches()` identify six conserved functional cassettes across adjacent rings: `lacZα`, `ori`, and `AmpR` carry forward in direct orientation from `pUC19` through `pBluescript II SK(+)` into `pcDNA3.1(+)`, while `f1 ori` undergoes a clean 429 bp inversion between `pBluescript II SK(+)` and `pcDNA3.1(+)`.

{{step:case-circular-rings:source}}

## Concentric rings, corridors and two-sided cassettes {#rings}

`layout_sequences(group_by = seq_groups(...))` assigns the three rings from outside to inside, and each `layout_ring()` opens an aligned 12 o'clock header gap (`start_angle = -angular_gap / 2`) so the three ring names stack cleanly without touching any backbone or ribbon. Unstroked low-saturation ribbons use `position_offset_ends()` to leave a breathing gap beside the arrows, while `pBluescript II SK(+)` places `lacZα` on the inner face (opposite `pUC19`) and `f1 ori` on the outer face (opposite `pcDNA3.1(+)`) to eliminate crowding.

{{snippet:case-circular-rings:rings}}

## Outer GC% track and perimeter callouts {#tracks-labels}

A 300 bp sliding-window GC% track (`layout_track(..., rings = "Outer")`) and repelled horizontal elbow labels sit solely around the outer perimeter, keeping the interior corridors calm. Note that this publication figure places the stacked 12 o'clock ring headers directly in the top gap with `geom_text()`; for routine circular plots, `geom_seq_label()` and `geom_seq_label_circle_center()` handle sequence labelling automatically without manual coordinates.

{{snippet:case-circular-rings:tracks-labels}}

## Complete code and figure {#complete}

{{example:case-circular-rings}}

> **Related topics:** [Multi-ring circular maps](circular-rings.md) covers `layout_ring()` and crossing diagnostics; [Scale scope](scale-scope.md) explains scoped fill legends and track axes.
