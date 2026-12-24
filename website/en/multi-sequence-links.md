Pairwise relationships between sequences come in two distinct forms: **interval links** carrying a start and end on both references (drawn as ribbons whose end widths scale to true bp/aa spans) and **point links** recording one single position per side (drawn as curves or lines). Choose the geometry that matches the evidence you actually have.

## Keep both interval spans with ribbons {#intervals}

Each interval-link row records `seq_id`, `start`, `end` on the first sequence and `seq_id2`, `start2`, `end2` on the second. Coordinates are one-based and closed (`20..40` spans 21 bases; `70..75` spans 6 bases).

Here `geom_link_ribbon()` draws two matches between A (`100 bp`) and B (`80 bp`): a 21 bp match (`A 20–40` ↔ `B 30–50`) and a shorter 6 bp match (`A 70–75` ↔ `B 10–15`). Notice how each ribbon end takes its width strictly from its own interval, and the crossing immediately shows that the two loci appear in reversed order along A and B.

{{example:paired-ribbons}}

## Join single positions with point links {#points}

When your dataset records single positions (`pos` and `pos2`) — such as paired mutations, interaction contacts, or marker pairs — draw them with **`geom_link_line()`**. Below, the midpoints of the two intervals (`30 ↔ 40` and `72 ↔ 12`) connect as clean curves.

{{example:link-midpoints}}

A point line intentionally omits span width; whenever interval bounds are known, keep `geom_link_ribbon()` so wider and narrower alignments stay visually distinguishable.

## Strand, inversions, filtering and display instances {#evidence}

Keep three scientific rules in mind whenever reading or preparing link tables:

- **Visual crossing is not the same as inversion:** a crossing between two ribbons indicates a *relative order change* on the displayed axes. Biological inversion of a single match is recorded in **`strand` and `strand2`** (`"+"` vs. `"-"`) — when mapped in `geom_link_ribbon()`, inverted matches twist naturally along the ribbon.
- **Screen and summarize before overplotting:** use `filter_ggchord_links()` to screen by `min_identity_pct` or `min_length`, `deduplicate_ggchord_links()` to drop redundant hits, and `bundle_ggchord_links()` or `stat_link_bundle()` to group dense collinear alignments without losing provenance.
- **Target specific copies with `instance_id`:** when a sequence appears more than once (such as mirrored banks in `coord_sankey()` or split display windows), specify `instance_id` / `instance_id2` so links attach unambiguously.

> **Further reading in Data and operations:** See [Read alignments and relationships](import-relations.md), [Evidence operations](evidence-operations.md#validate), and [Scale scope](scale-scope.md).

Next: compare how the exact same sequences and match appear across all four multi-sequence projections in [Compare four coordinate systems](multi-sequence-views.md).
