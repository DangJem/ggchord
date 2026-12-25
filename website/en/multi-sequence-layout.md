`layout_sequences()` controls sequence order, orientation, relative length scaling, grouping (`seq_groups()`), and display windows across Chord, Collinear, Spokes, Sankey, and multi-ring Circular views. For automated order and orientation suggestions that reduce link crossings, `suggest_sequence_layout()` computes candidate arrangements from an interval link table.

The examples below compare two sequences named A (100 bp) and B (80 bp), joined by one match from 20–40 bp on A to 30–50 bp on B. Moving or flipping a displayed sequence updates its position on the page while leaving source coordinates unchanged.

## Reverse one displayed sequence {#direction}

Move B to the top and reverse A by name. The arrow on A now points left. The ribbon still joins A at 20–40 bp to B at 30–50 bp.

{{example:order-orientation}}

Across coordinate systems, `layout_sequences()` also controls inter-sequence spacing (`gap`), discontinuous window spacing (`segment_gap`), and shared grouping via `seq_groups()` (which turns into `group_gap` on Chord, Collinear, Spokes, and Sankey, or concentric rings when paired with `coord_circular(rings = "groups")` and `layout_ring()`). In a Chord or Spokes view, set `radius` and `curvature` on the coordinate (and `gap` in `layout_sequences()`) by sequence name; compare a single change at a time with [the named radius example](parameters.md#scalar).

## Compare proportions on equal-length rows {#length}

With `length_mode = "equal"`, both rows have the same visual width. Their end ticks give the true lengths of 100 and 80 bp. The 21 bp interval therefore occupies a larger share of the B row.

{{example:layout-equal}}

Keep a distinction between fraction and distance here. The same 21 bp is about a fifth of A and about a quarter of B. Use the coordinate ticks to compare base-pair distances once the rows have equal visual length.

## Crop display windows and mark breaks {#windows}

When studying long molecules, you often want to omit an uninformative interior span without renumbering genes back to `1`. Pass a `windows` table (`instance_id`, `seq_id`, `start`, `end`, plus optional `row_id` to keep segments on one collinear row) into `layout_sequences()`, then mark the omitted boundary with **`geom_seq_break()`**.

{{example:layout-windows-breaks}}

Here `Phage_A` is split across two display instances (`Phage_A_left` covering `1..400` and `Phage_A_right` covering `550..1000`) separated by a `double_slash` break; the right segment resumes at `550` rather than resetting to `1`. Meanwhile `Phage_B` is reversed (`orientation = c(Phage_B = -1)`) so the minus-strand match untwists naturally while every tick preserves its original coordinate.

Note one structural rule in `coord_collinear()`: `windows` with `row_id` and `group_by = seq_groups()` both allocate display rows and cannot be combined on the same plot. Use `windows` + `row_id` for segmented rows, and `group_by = seq_groups()` for clade-grouped whole references.

## Choose the receiving copy of a reference {#instances}

Windows `top` and `bottom` both display A. The middle row displays B. The two connection rows name `instance_id` and `instance_id2` directly. One ribbon runs from top to middle and the other from bottom to middle.

Before drawing, read the two pairs of instance IDs. The top and bottom copies of A each connect once to the middle copy of B. This predicts which rows the two ribbons will meet.

{{step:layout-instances:addresses}}

Use those instance IDs in the layout and the ribbons. Each ribbon should reach its designated copy.

{{example:layout-instances}}

Return to [Chord](chord.md), [Collinear](collinear.md), [Spokes](radial-synteny.md), [Sankey](sankey.md), or [Multi-ring circular maps](circular-rings.md) to apply these rules in a specific coordinate system, or inspect [coordinate identities](coordinates-identity.md) for windows and instances.
