Pairwise alignments are inherently directional: every hit links a **query** interval to a **subject** interval. `coord_sankey()` mirrors all references onto a query bank (left) and a subject bank (right), turning interval matches into crisp directional ribbons whose end widths stay proportional to true sequence lengths.

## Follow one directed comparison {#draw}

Both A and B appear on each side. The single record connects A on the query bank to B on the subject bank; mirrored copies without matches stay visible without fabricating reverse links.

{{example:views-sankey}}

To draw a match running from B (query) to A (subject), include an explicit row with `seq_id = "B"` and `seq_id2 = "A"`.

## Compare two interval widths {#adapt}

Adding a 6 bp match (A `70–75` → B `10–15`) beside the 21 bp match makes width differences immediately legible against each bank's coordinate ruler.

{{example:first-sankey}}

## Tune banks, directional tips and mirrored instances {#copies}

Key controls in `coord_sankey()` operate directly in millimetres:

- `column_gap` widens or tightens the ribbon corridor between query and subject banks.
- `row_gap` and `group_gap` control spacing within and between sequence groups (`seq_groups()`).
- `axis = "x"` flips the layout into top (query) and bottom (subject) horizontal banks.
- `geom_link_ribbon(tip = "to")` (or `"from"` / `"both"`) adds directional arrowheads to ribbons.
- Mapping `instance_id` (`"left:<seq_id>"` or `"right:<seq_id>"`) targets genes or labels to one bank only.

> **Related topics in Data and operations:** [Coordinates, instances and identity](coordinates-identity.md) and [Sequence layout, windows and groups](multi-sequence-layout.md).

Next: [Horizontal banks, directional tips and per-side annotations](sankey-controls.md).

## Flagship figures {#flagships}

Inspect the four-genome Sankey flagship combining mirrored backbones, per-side CDS labels, and identity-coloured ribbons.

{{flagships:sankey}}
