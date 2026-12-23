When you want to compare gene order, inversions, and relative distances along several genomes, lay the sequences out on parallel rows with `coord_collinear()`. Each sequence keeps its own true coordinate ruler, so bands crossing between rows immediately reveal rearrangements while keeping every source interval intact.

## Find one interval pair on two rows {#draw}

`coord_collinear()` places each reference on a horizontal row by default (`axis = "x"`). Here A spans 100 bp and B spans 80 bp; follow the band from 20–40 bp on A to 30–50 bp on B.

{{example:views-collinear}}

## Add a narrower interval pair {#adapt}

The second row joins 70–75 bp on A to 10–15 bp on B. Its six-base span on each reference makes it visibly narrower than the first band.

{{example:first-collinear}}

Reading A from low to high, the wide match comes first and the narrow match second; reading B from low to high, the narrow match comes first. The crossing immediately shows a rearrangement between these two loci in this layout. To determine the orientation of each individual alignment, check its `strand` and `strand2` fields.

## Tune row spacing, alignment, curvature and shared axes {#shared-axis}

`coord_collinear()` exposes dedicated physical controls for common comparative layouts:

- `axis = "y"` switches from horizontal rows to vertical columns;
- `row_gap` (in mm) adjusts spacing between parallel rows, while `segment_gap` sets spacing between multiple windows sharing a row;
- `align` (`"left"`, `"center"`, `"right"`, or `"anchor"` with an `anchor` table) aligns homologous landmarks across rows;
- `curvature` bends collinear backbones smoothly when you want arched synteny layouts;
- Combine `layout_sequences(group_by = seq_groups(...))` with `geom_seq_group_label()` to group clades or chromosomes.

When straight rows share the same coordinate origin, direction, and scale, add a shared position axis instead of repeating local ticks on every row:

```{.r}
scale_seq_continuous(
  guide = guide_seq_axis(placement = "shared")
)
```

Use `position = "top"` for the upper edge (or `"left"` / `"right"` when `axis = "y"`). Keep the default local axes whenever rows use different origins, directions, or length scales.

## Read nonadjacent rows {#neighbours}

In the [four-genome collinear case](case-collinear.md), one ribbon layer links adjacent rows and a second layer routes longer-range matches past intermediate rows. If a row is reversed or shifted, use its sequence label and tick ruler to verify each endpoint.

> **Further reading in Data and operations:** See [Sequence layout, windows and groups](multi-sequence-layout.md) for equal-length mode, flipping rows, and `seq_groups()`, [Positions and labels](annotations.md) for gene stacking, and [Quantitative tracks](tracks.md) for adding signal tracks above or below collinear rows.

Continue to [Paired strands and polarity](collinear-pairs.md).

## Flagship figures {#flagships}

Explore the complete four-genome collinear comparison with gene arrows, nonadjacent ribbons, and labelled landmarks.

{{flagships:collinear}}
