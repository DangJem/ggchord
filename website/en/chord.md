A chord diagram places multiple sequences around a shared circle so every pairwise homology ribbon travels across the interior space. Because arc length stays proportional to each reference's full length (`1..L`), you can compare both where matches sit and how much of each molecule they occupy.

We build a chord plot in three incremental steps: first the reference arcs alone, then one homology ribbon, and finally two stranded gene arrows.

## Place the two references on the circle {#backbones}

The reference table registers sequence **A** (100 bp) and sequence **B** (80 bp). `geom_seq_arrow()` draws each backbone as a directional ruler, and `coord_chord()` bends them onto circular arcs proportional to their true lengths.

{{example:first-backbones}}

The terminal arrowhead on each backbone indicates the *display direction* of that ruler. When you reverse or reorder a sequence later, this arrow tells you which way coordinates run; individual gene arrows added on top carry their own biological strand.

Check position 40 bp on both arcs: it sits halfway along B (80 bp) and two-fifths of the way along A (100 bp). Supplying true full lengths is what keeps those proportions honest.

## Trace one interval pair {#draw}

Adding `geom_link_ribbon()` connects positions 20–40 bp on A to 30–50 bp on B from a one-row link table.

{{example:first-chord}}

Intervals in `ggchord` are one-based and closed at both ends, so `20..40` spans 21 bases. Each ribbon edge anchors to the exact start and end coordinates on its reference, letting wide and narrow matches stay visually distinct.

## Locate a coding interval {#features}

Now overlay two genes from a separate feature table: a plus-strand coding interval at 60–75 bp on A and a minus-strand interval at 12–20 bp on B. Both layers share the same backbone coordinates without merging the gene and link tables. See [strand and gene lanes](chord-features.md) for overlapping features.

{{example:first-features}}

## Use your own references {#adapt}

Pass any table with unique `seq_id` identifiers (preserving version suffixes such as `.1`) and complete `length` values in matching units. On `coord_chord()`, adjust `angular_gap`, `curvature`, and `group_gap` directly; when matches grow dense, combine `suggest_sequence_layout()`, `stat_link_bundle()`, and `stat_link_density()` in [Density, bundling and grouping](chord-density.md).

> **Related topics in Data and operations:** [Data model and minimal tables](data.md), [Explicit mappings and layer grammar](layer-grammar.md), [Sequence layout, windows and groups](multi-sequence-layout.md), and [Positions and labels](annotations.md).

Next: [strand and gene placement on chord backbones](chord-features.md).

## Flagship figures {#flagships}

See how ribbons, stranded CDS arrows, and tangent sequence labels scale to four complete viral genomes.

{{flagships:chord}}
