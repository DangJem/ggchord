A Sankey diagram mirrors every reference onto a query bank and a subject bank, turning directional sequence relationships into clean proportional flows. Beyond the default vertical two-column view, `coord_sankey()` lets you flip the banks horizontally, attach directional arrowheads to ribbons, bundle dense hits, and annotate the left and right banks independently using display instance IDs.

## Horizontal banks, hit bundling and directional ribbon tips {#horizontal-and-tips}

Setting `coord_sankey(axis = "x")` rotates the two banks into a top query row and a bottom subject row — ideal for wide landscape panels where horizontal space exceeds vertical height. Tune `column_gap` to widen the central ribbon corridor and `row_gap` (or `group_gap`) to separate references within each bank.

When pairwise alignments contain dozens of adjacent short hits, preprocess them with **`bundle_ggchord_links()`** (which merges nearby collinear hits into summary corridors recording `n_members`), then add `tip = "to"` (or `"from"`, `"both"`) on `geom_link_ribbon()` to show query-to-subject direction directly on every ribbon.

{{example:sankey-horizontal-tips}}

## Annotate the query and subject banks independently {#instances}

Because every reference appears **twice** in a Sankey diagram — once on the left/query bank and once on the right/subject bank — `ggchord` assigns distinct display instance identifiers (`"left:<seq_id>"` and `"right:<seq_id>"`, or `"top:<seq_id>"` / `"bottom:<seq_id>"` when `axis = "x"`).

Mapping `instance_id` inside any layer lets you keep each bank visually uncluttered: for example, placing stranded CDS gene arrows only on the left query bank while keeping clean bold sequence titles on the right bank.

{{example:sankey-instance-filter}}

> **Data and operations deep dive:** Read how display instances preserve single-source identity in [Coordinates, instances and identity](coordinates-identity.md), and explore link filtering and bundling helpers in [Evidence operations](evidence-operations.md).
