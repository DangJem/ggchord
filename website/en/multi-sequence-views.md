All four panels below render the exact same data — sequence A (100 bp), sequence B (80 bp), and a single 21 bp match (`A 20–40` ↔ `B 30–50`) — changing only the final `coord_*()` line. Compare how each projection shapes visual reading before selecting a view for your own comparison.

## Choose a view by the question {#comparison}

Use circular arcs (`Chord`) for global overviews, parallel rows (`Collinear`) for gene order and distance, radiating axes (`Spokes`) for hub-to-partner relationships, and mirrored columns (`Sankey`) for directed query-to-subject flows.

{{example:guide-four-views}}

## Arcs for global relationships {#chord}

Follow the ribbon between B (`30–50 bp`) and A (`20–40 bp`) around the circle; A occupies a proportionally larger arc matching its 100 bp length. See [Chord plots](chord.md).

{{example:views-chord}}

## Parallel rows for order and distance {#collinear}

Both rulers start on the left, making the same 21 bp span visibly occupy a larger fraction of the shorter 80 bp row B. See [Collinear plots](collinear.md#adapt).

{{example:views-collinear}}

## Radiating spokes around a hub {#radial}

Both sequences extend straight outward from the central hub, leaving open angular wedges for connecting ribbons. See [Spokes plots](radial-synteny.md#adapt).

{{example:views-radial}}

## Mirrored banks for query and subject roles {#sankey}

A sits in the query column (left) and B in the subject column (right); unused mirrored copies stay visible for reverse-direction matches without inventing links. See [Sankey plots](sankey.md#adapt) or [Dot plots](dotplot.md).

{{example:views-sankey}}
