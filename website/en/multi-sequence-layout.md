Choose a layout after identifying your source references. Keep one original HSP open alongside the figures as you change its visual context.

## Reverse one displayed sequence {#direction}

Start with the three matches on parallel backbones. Move MT118296.1 to the top and set the orientation of MT108731.1 to −1 by accession. The longer row moves down and its arrow points left. The interval coordinates and biological strands in the source file are unchanged.

{{example:order-orientation}}

In a chord view, use `layout_sequences()` for `radius`, `curvature` and `angular_gap`. A smaller radius brings one backbone inward; angular spacing opens a gap between neighbours. Compare a single change at a time with [the named radius example](parameters.md#scalar).

## Compare proportions on equal-length rows {#length}

With `length_mode = "equal"`, both rows have the same visual width. Their end ticks still show 64,323 and 32,090 bp. The longest HSP fills a larger fraction of the subject than of the query. To compare physical sequence lengths, draw the original proportional rows.

{{example:layout-equal}}

## Choose the receiving copy of a reference {#instances}

The windows called `top` and `bottom` both display MT108731.1. `qinstance` and `sinstance` assign the first match to the top copy and two shorter matches to the bottom copy. The middle row displays MT118296.1 once. This accounts for all three records without duplicating them.

{{example:layout-instances}}

Use [collinear coordinates](collinear.md) to compare gene order and alignments on rows, or inspect [coordinate identities](coordinates-identity.md) for windows and instances.
