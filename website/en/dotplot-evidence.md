A dotplot can be made easier to read by selecting rows or changing the appearance of the segments. Only the first operation changes which observations are represented.

## Count the original segments {#before}

The [original BLAST file](evidence-operations.md#validate) records seven HSPs for this pair. The teaching dataset `ribbon_data_example` retains three, with alignment lengths of 24,856, 4,412 and 302 columns. Inspect all three first. Alignment length counts aligned columns, including gaps, so a span on one reference can have a different length.

{{example:dotplot-pair}}

## Set a recorded selection and map two measurements {#after}

For this illustration retain rows with at least 1,000 alignment columns. Two remain. Colour encodes measured percentage identity and linewidth encodes measured alignment length. The short mark near subject base 403 has disappeared because its source row was filtered out.

{{example:dotplot-length-filter}}

## Keep a row per observed HSP {#summaries}

A merged or binned interval can enclose several observed matches and the gaps between them. Dotplot requires original HSPs with integer, ordered endpoints inside both full references. A summary interval belongs in a ribbon or a statistics view. Keep the original table for [the comparison matrix](dotplot-matrix.md), and inspect [aggregation and provenance](evidence-operations.md) if you also need a summary.
