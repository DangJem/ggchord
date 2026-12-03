A falling segment can arise from strand direction or from a reversed display axis. Use a single HSP with known direction to separate the two effects.

## Fix the source record {#baseline}

Keep the MT108731.1 → MT118296.1 HSP that spans 26,298–51,139 bp on the query. Both sequence coordinates increase together in the original match. With normal axes the segment rises.

{{example:first-dotplot}}

## Reverse just the subject axis {#flip}

Set `y_orientation = -1` on `layout_dotplot()`. The same segment now falls. Reverse only x and it also falls; reverse both axes and it rises again. All four views use the same source coordinates and strand evidence. A comparison of unrelated plots should start by checking both axis directions.

{{example:dotplot-flip-axis}}

## Choose the order and gaps on each axis {#orders}

Use `x_order` and `y_order` separately when several references share an axis. `x_gap` and `y_gap` separate reference blocks in source units. Named direction or gap values follow the named reference on their own axis. These settings move a record on the canvas; the query and subject roles still come from its input row.

Continue to [screening and styling the observed HSPs](dotplot-evidence.md).
