The example compares two sequences named A (100 bp) and B (80 bp). Its one match joins bases 20–40 on A to bases 30–50 on B. We will put B above A and turn A around. After drawing, find A’s 20–40 interval again: its position on the page follows the layout, while its coordinates in the match table stay the same.

## Reverse one displayed sequence {#direction}

Move B to the top and reverse A by name. The arrow on A now points left. The ribbon still joins A at 20–40 bp to B at 30–50 bp.

{{example:order-orientation}}

In a chord view, use `layout_sequences()` for `radius`, `curvature` and `angular_gap`. A smaller radius brings one backbone inward; angular spacing opens a gap between neighbours. Compare a single change at a time with [the named radius example](parameters.md#scalar).

## Compare proportions on equal-length rows {#length}

With `length_mode = "equal"`, both rows have the same visual width. Their end ticks give the true lengths of 100 and 80 bp. The 21 bp interval therefore occupies a larger share of the B row.

{{example:layout-equal}}

Keep a distinction between fraction and distance here. The same 21 bp is about a fifth of A and about a quarter of B. Use the coordinate ticks to compare base-pair distances once the rows have equal visual length.

## Choose the receiving copy of a reference {#instances}

Windows `top` and `bottom` both display A. The middle row displays B. The two connection rows name `instance_id` and `instance_id2` directly. One ribbon runs from top to middle and the other from bottom to middle.

Before drawing, read the two pairs of instance IDs. The top and bottom copies of A each connect once to the middle copy of B. This predicts which rows the two ribbons will meet.

{{step:layout-instances:addresses}}

Use those instance IDs in the layout and the ribbons. Each ribbon should reach its designated copy.

{{example:layout-instances}}

Use [collinear coordinates](collinear.md) to compare gene order and alignments on rows, or inspect [coordinate identities](coordinates-identity.md) for windows and instances.
