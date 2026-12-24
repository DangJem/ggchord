All four panels below render the exact same data — sequence A (100 bp), sequence B (80 bp), and a single 21 bp match (`A 20–40` ↔ `B 30–50`) — changing only the final `coord_*()` line. Compare how each projection shapes visual reading before selecting a coordinate system for your own study.

## Choose a coordinate system by biological question {#comparison}

| Coordinate system | Geometry | Best biological question |
| --- | --- | --- |
| `coord_chord()` | Sequences arranged as arcs around one circle | Global all-vs-all synteny and relative genome proportions |
| `coord_collinear()` | Parallel straight rows or vertical columns | Gene order, inversions, collinear micro-synteny, anchor alignment |
| `coord_spokes()` | Straight rulers radiating from a central hub | One focal genome compared against multiple partners in open wedges |
| `coord_sankey()` | Mirrored query and subject banks | Directed query → subject flows with crisp comparative band widths |

{{example:guide-four-views}}

## Arcs for global relationships {#chord}

Follow the ribbon between A (`20–40 bp`) and B (`30–50 bp`) around the circle; A occupies a proportionally larger arc matching its 100 bp length. Dive deeper in [Chord diagrams](chord.md).

{{example:views-chord}}

## Parallel rows for order and distance {#collinear}

Both straight rulers start on the left, making the exact same 21 bp span visibly occupy a larger fraction of the shorter 80 bp row B. Dive deeper in [Collinear plots](collinear.md#adapt).

{{example:views-collinear}}

## Radiating spokes around a hub {#radial}

Both sequences extend straight outward from the central opening, leaving open angular wedges for connecting ribbons and external tip labels. Dive deeper in [Spokes plots](radial-synteny.md#adapt).

{{example:views-radial}}

## Mirrored banks for query and subject roles {#sankey}

A sits in the query bank (left) and B in the subject bank (right); unused mirrored copies stay visible for reverse-direction matches without fabricating links. Dive deeper in [Sankey views](sankey.md#adapt) or [Alignment dot plots](dotplot.md).

{{example:views-sankey}}

Ready to explore each coordinate system in depth? Start with [Chord diagrams](chord.md#backbones).
