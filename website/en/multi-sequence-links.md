Pairwise relationships come in two distinct forms: **interval matches** carrying a start and end on each reference (drawn as ribbons whose widths scale to true bp/aa spans) and **point pairs** recording one single position per side (drawn as lines). Choose the geometry that matches the evidence you actually have.

## Keep both interval spans with ribbons {#intervals}

One link row specifies `seq_id`, `start`, `end` on the first sequence and `seq_id2`, `start2`, `end2` on the second. Coordinates are one-based and inclusive (`20..40` spans 21 bases).

{{example:first-chord}}

Switching to `coord_collinear()` and adding a shorter 6 bp match (`A 70–75` ↔ `B 10–15`) contrasts the two widths directly along straight rulers. Each ribbon end derives its width purely from its own interval, and crossing paths show relative order changes without distorting either span.

{{example:paired-ribbons}}

## Join single positions with point links {#points}

When your dataset records single positions (`pos` and `pos2`) rather than spans, draw them with `geom_link_line()`. Here the midpoints of the two intervals (`30 ↔ 40` and `72 ↔ 12`) are plotted as clean curves.

{{example:link-midpoints}}

A point line intentionally drops span width; whenever interval bounds are known, keep `geom_link_ribbon()` so width stays legible.

## Direction, identity and display instances {#evidence}

Read biological orientation from `strand` and `strand2` rather than assuming a visual crossing implies inversion — reversing a displayed sequence can create or remove crossings on screen. To colour ribbons by percent identity, see [scoped fill scales](styling.md); to audit merged bundles, see [Evidence operations](evidence-operations.md#validate); to target a repeated copy of a reference, see [display instances](multi-sequence-layout.md#instances).
