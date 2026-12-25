Pairwise alignments are inherently directional: every hit links a **query** interval to a **subject** interval. `coord_sankey()` mirrors all references onto a query bank (left) and a subject bank (right), turning interval matches into crisp directional ribbons whose end widths stay proportional to true sequence lengths.

## Compare directed interval widths across mirrored banks {#draw}

Both A (100 bp) and B (80 bp) appear on each side. Below, two records flow from A on the query bank (left) to B on the subject bank (right): a 21 bp match (`A 20–40` → `B 30–50`) and a 6 bp match (`A 70–75` → `B 10–15`). Mirrored copies without outgoing or incoming matches stay visible without fabricating reverse links; to draw a hit running from B (query) to A (subject), include an explicit row with `seq_id = "B"` and `seq_id2 = "A"`.

{{example:first-sankey}}

## Core `coord_sankey()` controls {#adapt}

Key controls in `coord_sankey()` operate directly in millimetres:

- `column_gap` widens or tightens the ribbon corridor between query and subject banks.
- `layout_sequences(gap = ..., group_gap = ...)` controls spacing within and between sequence groups (`seq_groups()`).
- `axis = "x"` flips the layout into top (query) and bottom (subject) horizontal banks.
- `geom_link_ribbon(tip = "to")` (or `"from"` / `"both"`) adds directional arrowheads to ribbons.

## Mirrored display instances {#copies}

Because each sequence appears twice in a Sankey view, `ggchord` gives the query copy the display instance ID **`"left:<seq_id>"`** and the subject copy **`"right:<seq_id>"`** (even when `axis = "x"` rotates the banks horizontally). Mapping `instance_id` inside `geom_gene()` or `geom_seq_label()` lets you annotate only one side without duplicating labels.

> **Related topics in Data and operations:** [Coordinates, instances and identity](coordinates-identity.md) and [Sequence layout, windows and groups](multi-sequence-layout.md).

Next: lay out horizontal banks, bundle dense hits with directional tips, and filter per-bank annotations in [Horizontal banks, directional tips and per-side annotations](sankey-controls.md).

## Flagship figures {#flagships}

Inspect the four-genome Sankey flagship combining mirrored backbones, per-side CDS labels, and identity-coloured ribbons.

{{flagships:sankey}}
