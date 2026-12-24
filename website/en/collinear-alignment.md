Horizontal rows are only the starting point for `coord_collinear()`. Tall journal columns often call for vertical stacks, comparative operon figures need every genome lined up on a shared marker gene (`anchor`), and uniformly anchored rows read faster with a single shared axis and physical scalebar.

## Switch to vertical columns and mark sequence ends {#vertical-and-ends}

Passing `coord_collinear(axis = "y", align = "center")` turns sequences into vertical columns while keeping every layer rule unchanged. Adding `curvature = 0.25` on `geom_link_ribbon()` arcs connections across intermediate sequences cleanly, while **`annotation_seq_end_line()`** and **`annotation_seq_end_label()`** place terminal end-caps and `5'`/`3'` polarity labels directly at `start` and `end`.

{{example:collinear-vertical-anchor}}

## Line up uneven loci on a homologous `anchor` gene {#anchor-alignment}

Standard `align = "start"` (default), `"center"`, or `"end"` aligns sequences by their edges or midpoints. When comparing operons or gene clusters of different lengths, however, you usually want a conserved marker gene (such as `recA`) to form one crisp vertical column across all genomes.

Pass a small data frame (`seq_id` and `pos`) to **`coord_collinear(anchor = ...)`**: every sequence shifts horizontally so its anchor coordinate lands on the exact same vertical line while keeping each row's own `1..L` tick numbers intact.

{{example:collinear-anchor-demo}}

## Shared rulers, scalebars and break marks {#alignment-and-scalebar}

When every row shares the same origin and direction (i.e. without per-row `anchor` shifts or reversed rows), replace duplicate tick rulers with `guide_seq_axis(placement = "shared")`, add a physical **`annotation_seq_scalebar()`**, and mark omitted interiors with **`geom_seq_break()`**. If `anchor` shifts individual origins apart, `ggchord` refuses a misleading single shared ruler so you use per-row local rulers or a relative scalebar instead.

{{example:collinear-shared-scalebar}}

> **Related topics in Data and operations:** [Sequence layout, windows and groups](multi-sequence-layout.md) and [Themes and palettes](themes-palettes.md).

Continue to the complete four-genome worked study in the [four-genome collinear flagship](case-collinear.md).
