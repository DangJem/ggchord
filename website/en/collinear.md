When the core biological question is **gene order, inversions, or relative physical distance**, straight parallel rulers are easier to read than curved arcs. `coord_collinear()` lays each sequence on its own horizontal row (or vertical column) while preserving true coordinates along every track.

## Trace an interval pair across two rows {#draw}

By default (`axis = "x"`), `coord_collinear()` stacks references horizontally from top to bottom. Here A spans 100 bp and B spans 80 bp; the ribbon links 20–40 bp on A directly down to 30–50 bp on B.

{{example:views-collinear}}

## Spot rearrangements with a second ribbon {#adapt}

Add a second, shorter match pairing 70–75 bp on A with 10–15 bp on B. Each end reflects its exact 6 bp width, and the crossing immediately reveals that the two loci appear in opposite order along A and B.

{{example:first-collinear}}

A crossing between two ribbons shows a **relative order change** between the rows as currently drawn. To verify whether an individual match is inverted on the reverse strand, inspect its `strand` and `strand2` values (or flip a row with `layout_sequences(orientation = ...)`).

## Tune spacing, alignment, curvature and shared axes {#shared-axis}

Five layout options on `coord_collinear()` handle most comparative genomics layouts:

- `axis = "y"` rotates rows into vertical columns for tall journal panels.
- `row_gap` (mm) controls spacing between sequences; `segment_gap` controls spacing between windows sharing a row.
- `align` (`"start"`, `"center"`, `"end"`, or `"anchor"` with an `anchor` table) aligns uneven sequences by edge, midpoint, or a homologous landmark.
- `curvature` introduces gentle arching along backbones when needed.
- `layout_sequences(group_by = seq_groups(...))` pairs with `geom_seq_group_label()` to bracket clades.

When all rows start at the same origin with matching scale and orientation, replace repeated per-row ticks with one global axis:

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

Keep per-row local axes whenever rows differ in origin, orientation, or length scaling (`length_mode = "equal"`).

## Read non-adjacent rows {#neighbours}

In the [four-genome collinear flagship](case-collinear.md), one ribbon layer links adjacent rows while a second layer routes longer-range matches across intermediate rows. Check the backbone ticks and arrow direction whenever a row has been reversed.

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md), [Positions and labels](annotations.md), and [Quantitative tracks](tracks.md).

Next: [Paired strands and duplex polarity](collinear-pairs.md).

## Flagship figures {#flagships}

Inspect the four-genome collinear flagship combining stranded CDS arrows, adjacent and long-range ribbons, and landmark labels.

{{flagships:collinear}}
