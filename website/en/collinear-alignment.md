Basic collinear plots arrange sequences horizontally from left to right. Real genomic figures often require vertical stacking for tall journal columns, curved ribbons connecting non-adjacent rows, terminal 5'/3' annotations, shared coordinate rulers, and explicit physical scalebars. This lesson covers each of those layout controls inside `coord_collinear()`.

## Switch to vertical columns and mark sequence ends {#vertical-and-ends}

Setting `coord_collinear(axis = "y")` rotates the sequence axis vertically while keeping every gene arrow, ribbon, and track grammar identical. When links skip across an intermediate row, adding a small `curvature` on `geom_link_ribbon()` arcs those ribbons cleanly across the corridor instead of cutting straight across unrelated genes.

To make sequence orientation immediately legible at both ends of every track, pair two dedicated annotation layers:

- **`annotation_seq_end_line()`** draws crisp terminal end-caps at `ends = "start"`, `"end"`, or `"both"`.
- **`annotation_seq_end_label()`** places strand or terminal markers (named by source `start` and `end`, such as `labels = c(start = "5'", end = "3'")`) just beyond each end-cap.

{{example:collinear-vertical-anchor}}

## Alignment modes, shared rulers and scalebars {#alignment-and-scalebar}

`coord_collinear()` supports four horizontal or vertical row-alignment strategies:

- `align = "start"` (default): aligns all rows at their start boundary.
- `align = "center"` or `align = "end"`: balances uneven reference lengths around a common midpoint or right edge.
- `anchor = data.frame(seq_id = ..., pos = ...)`: shifts each row so a chosen homologous landmark coordinate lines up vertically across every sequence.

When every row starts at the same origin with identical scale and direction (`align = "start"` and uniform orientation), you can replace redundant per-row tick axes with a single global ruler using `scale_seq_continuous(guide = guide_seq_axis(placement = "shared"))`. Because anchored rows deliberately shift individual origins, `ggchord` enforces scientific honesty by refusing a single shared origin ruler when row origins diverge — use per-row axes or a relative physical **`annotation_seq_scalebar()`** instead.

{{example:collinear-shared-scalebar}}

> **Data and operations deep dive:** Review multi-sequence display orientation and windowed sub-regions in [Sequence layout, windows and groups](multi-sequence-layout.md), and custom theme typography in [Styling, themes and palettes](styling.md).
