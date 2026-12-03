A connection row identifies two references and one interval on each. These illustrative pairs let you compare a ribbon with a line between two derived points. [Inspect real alignment evidence](evidence-operations.md#validate).

## Keep both interval spans {#intervals}

Follow the ribbon from A at 20–40 bp to B at 30–50 bp. Read both reference names together with their four bounds.

{{example:first-chord}}

Add a second row linking A at 70–75 bp to B at 10–15 bp. Its six-base span on either side makes it narrower than the first ribbon, which covers 21 bases per side.

{{example:paired-ribbons}}

## Join the midpoints of the same observations {#points}

Average each interval's start and end, rounding down. `geom_link_line()` joins `qpos` to `spos`. This gives 30 → 40 for the first row and 72 → 12 for the second. The original table retains the widths.

{{example:link-midpoints}}

Continue to [labels, fill and legends](styling.md). For a repeated reference, [choose the display instance](multi-sequence-layout.md#instances) at each endpoint.
