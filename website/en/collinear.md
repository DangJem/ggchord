When the core biological question is **gene order, inversions, or relative physical distance**, straight parallel rulers are far easier to read than curved arcs. `coord_collinear()` lays each sequence on its own horizontal row (or vertical column) while preserving exact `1..L` coordinates along every ruler.

## Spot rearrangements with crossing ribbons {#draw}

By default (`axis = "x"`), `coord_collinear()` stacks references horizontally from top to bottom. Below, A (`100 bp`) and B (`80 bp`) share two matches: a 21 bp match (`A 20–40` ↔ `B 30–50`) and a shorter 6 bp match (`A 70–75` ↔ `B 10–15`). Each ribbon end reflects its true base width, and the crossing immediately reveals that the two loci appear in opposite order along A and B.

{{example:first-collinear}}

A crossing between two ribbons shows a **relative order change** between the rows as currently drawn. To verify whether an individual match is inverted on the reverse strand, inspect its `strand` and `strand2` values (or flip a row with `layout_sequences(orientation = ...)`).

## Scale up to three real phage genomes {#adapt}

With real genomes, a single orientation flip often untangles dozens of crossing ribbons. Below, we plot three bacteriophages from `genome_comparison_example`, reverse `OQ646790.1` via `layout_sequences(orientation = c("MT108731.1" = 1, "MT118296.1" = 1, "OQ646790.1" = -1))`, separate plus- and minus-strand CDS with `position_lanes_strand()`, and scope independent fill scales with `scale_for()`.

{{example:collinear-intermediate}}

Look at the bottom backbone (`OQ646790.1`): its terminal arrow points left and its ticks run in reverse, while its gene arrows keep their true biological strands and every homology ribbon anchors to exact recorded positions.

## Core `coord_collinear()` layout options {#shared-axis}

Five common layout options handle almost every linear synteny figure:

- `axis = "y"` rotates rows into vertical columns for tall journal panels.
- `layout_sequences(gap = ..., segment_gap = ...)` controls physical spacing (mm) between sequences and between display windows sharing a row.
- `align` (`"start"`, `"center"`, or `"end"`) lines up uneven sequences by edge or midpoint; passing `anchor = data.frame(seq_id = ..., pos = ...)` aligns all rows on a homologous landmark coordinate instead.
- `curvature` introduces gentle arching along backbones when needed.
- `layout_sequences(group_by = seq_groups(...))` pairs with `geom_seq_group_label()` to bracket clades.

When all rows start at the same origin with matching scale and orientation, replace repeated per-row ticks with one global axis:

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

Keep per-row local axes whenever rows differ in origin (such as under `anchor`), orientation, or length scaling (`length_mode = "equal"`).

## Read non-adjacent rows {#neighbours}

In the [four-genome collinear flagship](case-collinear.md), one ribbon layer links adjacent rows while a second layer routes longer-range matches across intermediate rows. Always check the backbone ticks and arrow direction whenever a row has been reversed.

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md), [Positions and labels](annotations.md), and [Quantitative tracks](tracks.md).

Next: draw both complementary DNA strands with explicit 5′/3′ ends and staggered cuts in [Paired strands and duplex polarity](collinear-pairs.md).

## Flagship figures {#flagships}

Inspect the four-genome collinear flagship combining stranded CDS arrows, adjacent and long-range ribbons, and landmark labels.

{{flagships:collinear}}
