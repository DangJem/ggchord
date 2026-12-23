A pairwise alignment naturally carries two roles: the **query** sequence you ask about and the **subject** sequence you compare it against. `coord_sankey()` mirrors all references onto a query column (left) and a subject column (right), letting you trace directed interval flows cleanly from left to right with band widths scaled to true sequence lengths.

## Follow one directed comparison {#draw}

Both sequences appear on each side. The single match connects A on the query column to B on the subject column; unused copies remain available for reverse-direction observations.

{{example:views-sankey}}

To show a match with B as query and A as subject, supply an explicit row with `seq_id = "B"` and `seq_id2 = "A"`. Extra mirrored copies alone never fabricate observations.

## Compare two interval widths {#adapt}

Adding a second match from A (70–75 bp) to B (10–15 bp) contrasts a 6 bp span directly against the 21 bp span above it. Each ribbon end takes its width strictly from its own sequence ruler.

{{example:first-sankey}}

## Tune columns, rows, directional tips and mirrored instances {#copies}

`coord_sankey()` controls layout geometry directly in millimetres:

- `column_gap` adjusts horizontal separation between query and subject columns (`coord_sankey(column_gap = 30)`);
- `row_gap` sets vertical spacing between sequences within each column, and `group_gap` separates sequence groups from `seq_groups()`;
- `axis = "x"` rotates the mirrored columns into top/bottom rows;
- Pass `tip = "to"` (or `"from"` / `"both"`) on `geom_link_ribbon()` to emphasize flow direction;
- When annotating only one mirrored side, address the copy explicitly via `instance_id` (`"left:<seq_id>"` or `"right:<seq_id>"`).

> **Further reading in Data and operations:** See [Coordinates, units and identity](coordinates-identity.md) for selecting mirrored instances, and [Sequence layout, windows and groups](multi-sequence-layout.md) for synchronized ordering and grouping across both columns.

Continue to [comparing all four multi-sequence views](multi-sequence-views.md).

## Flagship figures {#flagships}

Inspect the four-genome Sankey flagship showing mirrored backbones, targeted instance labels, and directed homology ribbons.

{{flagships:sankey}}
