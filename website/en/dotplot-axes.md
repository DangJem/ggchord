A falling diagonal on a dot plot can come from two completely different sources: a biological reverse-strand inversion (`strand2 = "-"`) OR a reversed display axis (`y_orientation = -1`). Separating the two keeps every alignment slope unambiguous.

## Reverse an axis without changing the source strand {#flip}

Take the positive-strand match from the previous lesson (`A 20–40` ↔ `B 30–50`, both strands `"+"`), which rose cleanly from `(20, 30)` to `(40, 50)`. Setting `y_orientation = -1` inside **`layout_dotplot()`** reverses the vertical tick direction so the exact same positive-strand match now slopes *downward* on screen. Reversing only `x_orientation = -1` also flips it downward; reversing both axes makes it rise again. Always check both axis tick directions before interpreting slope as inversion.

{{example:dotplot-flip-axis}}

## Control order, gaps and group gutters on each axis {#orders}

When comparing multiple sequences along either axis, `layout_dotplot()` controls X (query) and Y (subject) independently:

| Argument | Unit | What it controls |
| --- | --- | --- |
| `x_order`, `y_order` | Character vector of `seq_id` | Display order along query (X) and subject (Y) axes |
| `x_orientation`, `y_orientation` | `1` / `-1` (scalar or named by `seq_id`) | Forward or reversed display direction per reference |
| `x_gap`, `y_gap` | **Source units (bp or aa)** | Space inserted between neighbouring references on the same axis |
| `x_group_by`, `y_group_by` | `seq_groups(...)` | Clade or species grouping along X / Y |
| `x_group_gap`, `y_group_gap` | **Fraction of total axis span** (e.g. `0.08`) | Extra gutter separating groups on X / Y |

Notice the unit distinction between `x_gap` (source coordinates, such as `5` bp or `4000` bp) and `x_group_gap` (proportional fraction of axis span, such as `0.08`). Changing axis order, direction, or gap moves blocks on the page while leaving query and subject roles untouched.

Continue to [Filter HSPs and map colour and linewidth](dotplot-evidence.md).
