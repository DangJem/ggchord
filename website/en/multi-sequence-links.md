For the ordered pair MT108731.1 → MT118296.1, the [source BLAST table](evidence-operations.md#validate) records seven HSPs. The teaching dataset `ribbon_data_example` retains three for this pair. Draw them as intervals and then as points to see how much of each observation survives.

## Keep both interval spans {#intervals}

First follow a single ribbon across the circle. On the query the two ends are 26,298 and 51,139 bp. On the subject they are 7,121 and 31,959 bp. Keep the accessions and four interval bounds together when selecting rows.

{{example:first-chord}}

Now draw the three records on parallel backbones for easier comparison. The shortest ribbon spans 302 bases on each reference. Use the strand fields to retain the biological direction while supplying ordered bounds.

{{example:paired-ribbons}}

## Join the midpoints of the same observations {#points}

Average each start and end, then round down to a base position. `geom_link_line()` reads `qpos` and `spos`. Each line now carries one position at either end. To recover the width of a match later, retain the original HSP table.

{{example:link-midpoints}}

Continue to [labels, fill and legends](styling.md). For a repeated reference, [choose the display instance](multi-sequence-layout.md#instances) at each endpoint.
