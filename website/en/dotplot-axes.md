A falling segment can arise from strand direction or from a reversed display axis. Use a single HSP with known direction to separate the two effects.

## Fix the source record {#baseline}

Use the same illustrative alignment from A at 20–40 bp to B at 30–50 bp. Both strands are positive. With increasing axes, the segment rises.

{{example:first-dotplot}}

Put a finger at the end with x = 20 and read y = 30. Slide along the segment to x = 40 and read y = 50. You have just read two increasing source positions. Keep those two coordinate pairs in mind for the next plot: it changes where the tick labels sit on the page.

## Reverse just the subject axis {#flip}

Set `y_orientation = -1` on `layout_dotplot()`. The same segment now falls. Reverse only x and it also falls; reverse both axes and it rises again. All four views use the same source coordinates and strand evidence. A comparison of unrelated plots should start by checking both axis directions.

{{example:dotplot-flip-axis}}

## Choose the order and gaps on each axis {#orders}

Use `x_order` and `y_order` separately when several references share an axis. `x_gap` and `y_gap` separate reference blocks in source units. Named direction or gap values follow the named reference on their own axis. These settings move a record on the canvas; the query and subject roles still come from its input row.

Continue to [screening and styling the observed HSPs](dotplot-evidence.md).
