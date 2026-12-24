Horizontal rows are only the starting point for `coord_collinear()`. Tall journal columns often call for vertical stacks, non-adjacent ribbons need gentle curvature, terminal ends benefit from explicit `5'`/`3'` markers, and aligned rows read faster with a single shared axis and physical scalebar.

## Switch to vertical columns and mark sequence ends {#vertical-and-ends}

Passing `coord_collinear(axis = "y", align = "center")` turns sequences into vertical columns while keeping every layer rule unchanged. Adding `curvature = 0.25` on `geom_link_ribbon()` arcs connections across intermediate sequences cleanly, while **`annotation_seq_end_line()`** and **`annotation_seq_end_label()`** place terminal end-caps and `5'`/`3'` polarity labels directly at `start` and `end`.

{{example:collinear-vertical-anchor}}

## Alignment modes, shared rulers and scalebars {#alignment-and-scalebar}

`coord_collinear()` offers four alignment modes:

- `align = "start"` (default): lines up all sequences at their left/bottom origin.
- `align = "center"` or `align = "end"`: centres uneven lengths or aligns their far ends.
- `anchor = data.frame(seq_id = ..., pos = ...)`: shifts each row so a chosen homologous coordinate lines up across every genome.

When every row shares the same origin and direction, replace duplicate tick rulers with `guide_seq_axis(placement = "shared")`, add a physical **`annotation_seq_scalebar()`**, and mark discontinuities with **`geom_seq_break()`**. If `anchor` shifts individual origins apart, `ggchord` refuses a misleading single shared ruler so you use local rulers or a relative scalebar instead.

{{example:collinear-shared-scalebar}}

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md) and [Themes and palettes](themes-palettes.md).
